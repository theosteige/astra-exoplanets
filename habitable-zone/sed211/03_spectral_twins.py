"""Step 3: Direct empirical LAMOST FITS spectral-twin analysis & empirical single-star template library.

Downloads ~140 high-S/N nearby LAMOST DR12 FITS spectra (in memory -> compact float32 npz cube <4 MB):
  1) ~70 unbiased nearby (d <= 75 pc) candidate spectral twins of EPIC 211904757 (NO cuts on M_K, M_G, BP-RP, RUWE, NSS)
  2) ~70 clean empirical template stars spanning M0-M6 (M ~ 0.095-0.56 Msun) across metallicities for exact
     flux-weighted composite spectrum synthesis in Steps 4-6.

Never modifies any read-only inputs. All outputs in ./sed211/.
"""
import gzip
import hashlib
import io
import json
import pathlib
import time
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

DATA_DIR = pathlib.Path("sed211/data")
OUT_DIR = pathlib.Path("sed211/results")
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGET_SID = 660995883467817472
TARGET_FITS_DIR = pathlib.Path("external_pixels/211904757/extra/lamost")
WGRID = np.arange(5800.0, 8900.0, 1.0)  # 3100 pixels, 1 A sampling in high-S/N red optical


def load_fits_bytes(raw: bytes):
    """Parse LAMOST FITS (raw or gzipped) and resample rest-frame vacuum flux & ivar onto WGRID."""
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    with fits.open(io.BytesIO(raw)) as hdul:
        hdr = hdul[0].header
        d = hdul[1].data
        w = np.asarray(d["WAVELENGTH"][0], dtype=float)
        f = np.asarray(d["FLUX"][0], dtype=float)
        iv = np.asarray(d["IVAR"][0], dtype=float)
        z = float(hdr.get("Z", 0.0))
        if not np.isfinite(z) or abs(z) > 0.01:
            z = 0.0
        wr = w / (1.0 + z)
        # Clean bad pixels
        bad = (~np.isfinite(f)) | (~np.isfinite(iv)) | (iv <= 0)
        if np.any(bad) and np.any(~bad):
            f = np.interp(wr, wr[~bad], f[~bad])
            iv = np.where(bad, 0.0, iv)
        fg = np.interp(WGRID, wr, f)
        ivg = np.interp(WGRID, wr, iv)
        # Normalize median flux at 7450-7550 A
        m75 = (WGRID >= 7450.0) & (WGRID <= 7550.0)
        sc = float(np.median(fg[m75]))
        if not np.isfinite(sc) or sc <= 0:
            raise ValueError("Invalid spectrum flux normalization")
        fg = fg / sc
        ivg = ivg * (sc * sc)
        meta = {
            "obsid": str(hdr.get("OBSID", "")),
            "date_obs": str(hdr.get("DATE-OBS", "")),
            "z": z,
            "snri": float(hdr.get("SNRI", np.nan)),
            "snrz": float(hdr.get("SNRZ", np.nan)),
            "subclass": str(hdr.get("SUBCLASS", "")),
        }
        return fg.astype(np.float32), ivg.astype(np.float32), meta


def coadd_target_spectra():
    """Co-add the 4 read-only LAMOST visits of EPIC 211904757 after aligning smooth continuum to best visit."""
    visits = []
    for fn in sorted(TARGET_FITS_DIR.glob("*.fits")):
        fg, ivg, meta = load_fits_bytes(fn.read_bytes())
        visits.append((fn.stem, fg, ivg, meta))
    # Reference visit: 714406052 (highest S/N: snri=220)
    ref_fg = next(v[1] for v in visits if v[0] == "714406052")
    x = (WGRID - 7400.0) / 1500.0
    mfit = (WGRID >= 6000.0) & (WGRID <= 8850.0)
    num = np.zeros_like(WGRID, dtype=float)
    den = np.zeros_like(WGRID, dtype=float)
    aligned = []
    for name, fg, ivg, meta in visits:
        ratio = np.clip(fg / np.maximum(ref_fg, 1e-4), 0.5, 2.0)
        poly = np.polyval(np.polyfit(x[mfit], ratio[mfit], 3), x)
        fa = fg / poly
        iva = ivg * (poly ** 2)
        aligned.append((name, fa, iva, meta))
        num += fa * iva
        den += iva
    coadd_f = (num / np.maximum(den, 1e-12)).astype(np.float32)
    coadd_iv = den.astype(np.float32)
    return coadd_f, coadd_iv, aligned


def spectral_mask():
    """Clean high-S/N red optical window masking major telluric O2/H2O bands and Halpha."""
    m = (WGRID >= 6050.0) & (WGRID <= 8820.0)
    # Mask Halpha (activity), O2 B-band (6865-6950), O2 A-band (7585-7700), strong H2O (7165-7340, 8115-8170, 8210-8350)
    # Keep Na I 8175-8205 and TiO/CaH bands cleanly!
    for lo, hi in [(6548, 6582), (6860, 6955), (7165, 7340), (7585, 7700), (8115, 8170), (8215, 8350)]:
        m &= ~((WGRID >= lo) & (WGRID <= hi))
    return m


def continuum_match_distance(spec_f, ref_f, mask):
    """Divide out smooth 3rd-order continuum ratio (removing LAMOST flux-cal slope drift) and compute RMS."""
    x = (WGRID - 7400.0) / 1500.0
    ratio = np.clip(spec_f[mask] / np.maximum(ref_f[mask], 1e-4), 0.3, 3.0)
    # Robust 2-pass polynomial fit
    c = np.polyfit(x[mask], ratio, 3)
    p = np.polyval(c, x[mask])
    resid = ratio - p
    ok = np.abs(resid - np.median(resid)) < 3.0 * (1.4826 * np.median(np.abs(resid - np.median(resid))) + 1e-4)
    if ok.sum() > 200:
        c = np.polyfit(x[mask][ok], ratio[ok], 3)
        p = np.polyval(c, x[mask])
    aligned = spec_f[mask] / p
    diff = (aligned - ref_f[mask]) / np.maximum(ref_f[mask], 0.1)
    # Compute both full RMS and clipped/robust MAD-RMS
    rms = float(np.sqrt(np.mean(diff ** 2)))
    mad = float(1.4826 * np.median(np.abs(diff - np.median(diff))))
    return rms, mad


def measure_indices(flux):
    """Measure classic Reid+1995 / Lepine+2007 M-dwarf spectral indices directly on vacuum rest-frame WGRID."""
    # Air->vacuum shift around 7000 A is +1.95 A, around 8200 A is +2.25 A
    def band(a_air, b_air):
        shift = 2.0 if a_air < 7500 else 2.25
        m = (WGRID >= a_air + shift) & (WGRID <= b_air + shift)
        return float(np.mean(flux[m]))

    tio2 = band(7058, 7061) / band(7043, 7046)
    tio3 = band(7092, 7097) / band(7079, 7084)
    tio4 = band(7130, 7135) / band(7115, 7120)
    tio5 = band(7126, 7135) / band(7042, 7046)
    cah2 = band(6814, 6846) / band(7042, 7046)
    cah3 = band(6960, 6990) / band(7042, 7046)
    na8189 = band(8172, 8199) / (0.5 * (band(8130, 8160) + band(8235, 8265)))
    ca2_8542 = band(8535, 8551) / (0.5 * (band(8505, 8525) + band(8560, 8580)))
    # Lepine+2013 zeta formula (cubic polynomial in CaH2 + CaH3)
    cah = cah2 + cah3
    tio5_z = -0.050 - 0.118 * cah + 0.670 * (cah ** 2) - 0.164 * (cah ** 3)
    zeta = (1.0 - tio5) / (1.0 - tio5_z)
    return dict(tio2=tio2, tio3=tio3, tio4=tio4, tio5=tio5, cah2=cah2, cah3=cah3, na8189=na8189, ca2=ca2_8542, zeta_calc=zeta)


def main():
    df = pd.read_csv(DATA_DIR / "gaia_lamost_2mass_wise.csv.gz", low_memory=False)
    df["dm"] = 5.0 * np.log10(100.0 / df["parallax"])
    df["d_pc"] = 1000.0 / df["parallax"]
    for b, col in [("G", "phot_g_mean_mag"), ("BP", "phot_bp_mean_mag"), ("RP", "phot_rp_mean_mag"),
                   ("J", "j_m"), ("H", "h_m"), ("K", "k_m"), ("W1", "w1mpro"), ("W2", "w2mpro")]:
        df[f"M_{b}"] = df[col] - df["dm"]
    df["G_K"] = df["phot_g_mean_mag"] - df["k_m"]
    df["J_K"] = df["j_m"] - df["k_m"]

    cc_ok = df["cc_flg"].astype(str).str.strip().isin(["000", "0", "0.0"])
    bl_ok = df["bl_flg"].astype(str).str.replace(".0", "", regex=False).str.strip() == "111"
    target = df[df["source_id"] == TARGET_SID].iloc[0]
    ref = df[
        (df["source_id"] != TARGET_SID)
        & (df["tmass_qual"] == "AAA")
        & cc_ok
        & bl_ok
        & (df["M_K"].between(4.5, 10.5))
        & (df["tio5"].between(0.10, 1.05))
        & (df["cah2"].between(0.15, 1.05))
        & (df["cah3"].between(0.35, 1.05))
        & (df["zeta"].between(0.20, 1.80))
        & (df["m_h"].between(-2.5, 1.0))
        & (df["teff"].between(2600, 4300))
    ].copy()

    # Co-add target's 4 LAMOST spectra
    tgt_f, tgt_iv, tgt_visits = coadd_target_spectra()
    mask = spectral_mask()
    tgt_idx = measure_indices(tgt_f)
    print("Target co-added spectrum measured indices:", {k: round(v, 4) for k, v in tgt_idx.items()})

    # Select Set 1: 70 UNBIASED nearby (d <= 75 pc) candidate spectral twins of target (purely on TiO/CaH/Na indices, NO phot/astrometry cuts!)
    pool_near = ref[(ref["d_pc"] <= 75.0) & (ref["snri"] >= 70.0)].copy()
    pool_near["d_idx"] = np.sqrt(
        ((pool_near["tio5"] - target["tio5"]) / 0.012) ** 2
        + ((pool_near["cah2"] - target["cah2"]) / 0.012) ** 2
        + ((pool_near["cah3"] - target["cah3"]) / 0.012) ** 2
        + ((pool_near["tio2"] - target["tio2"]) / 0.015) ** 2
        + ((pool_near["tio4"] - target["tio4"]) / 0.015) ** 2
        + ((pool_near["na"] - target["na"]) / 0.015) ** 2
    )
    cand_twins = pool_near.sort_values("d_idx").head(70).copy()
    cand_twins["role"] = "twin_cand"

    # Select Set 2: ~75 empirical single-star template grid spanning M_K = 5.2 to 9.6 across metallicity tiers
    # (Pick clean stars near median M_K at each (BP-RP, m_h) bin so templates span M0-M6 single stars cleanly)
    tpl_pool = ref[
        (ref["d_pc"] <= 75.0)
        & (ref["ruwe"] < 1.2)
        & (ref["non_single_star"] == 0)
        & (ref["ipd_frac_multi_peak"] == 0)
        & (ref["ewha"].between(-1.0, 1.5))  # inactive field dwarfs
    ].copy()
    tpl_rows = []
    mk_bins = np.linspace(5.2, 9.6, 15)  # 14 M_K bins (~0.31 mag wide, M ~ 0.56 down to 0.095 Msun)
    mh_bins = [(-0.65, -0.22), (-0.22, -0.02), (-0.02, 0.30)]
    for i in range(len(mk_bins) - 1):
        for j, (mh0, mh1) in enumerate(mh_bins):
            sub = tpl_pool[tpl_pool["M_K"].between(mk_bins[i], mk_bins[i + 1]) & tpl_pool["m_h"].between(mh0, mh1)]
            if len(sub) == 0:
                continue
            # Pick top 2 highest-S/N stars closest to bin median BP-RP (avoiding rare photometric outliers)
            med_c = sub["bp_rp"].median()
            sub = sub.assign(dc=np.abs(sub["bp_rp"] - med_c)).sort_values(["dc", "snri"], ascending=[True, False])
            # Take up to 2 stars with high S/N within 0.06 mag of median BP-RP
            good = sub[sub["dc"] <= 0.08].sort_values("snri", ascending=False).head(2)
            if len(good) == 0:
                good = sub.head(1)
            tpl_rows.append(good)
    tpl_df = pd.concat(tpl_rows, ignore_index=True).drop_duplicates("obsid").copy()
    tpl_df["role"] = "template"

    # Combine unique obsids to fetch
    fetch_df = pd.concat([cand_twins, tpl_df], ignore_index=True)
    # Preserve both roles if a star appears in both
    roles_map = fetch_df.groupby("obsid")["role"].apply(lambda s: ",".join(sorted(set(s)))).to_dict()
    fetch_df = fetch_df.drop_duplicates("obsid", keep="first").copy()
    fetch_df["roles"] = fetch_df["obsid"].map(roles_map)
    print(f"Downloading {len(fetch_df)} unique LAMOST DR12 FITS spectra (twins={len(cand_twins)}, templates={len(tpl_df)})...", flush=True)

    cube_path = DATA_DIR / "lamost_spectra_cube.npz"
    meta_path = DATA_DIR / "lamost_spectra_meta.csv"

    if cube_path.exists() and meta_path.exists():
        print("Loaded cached spectra cube!")
        npz = np.load(cube_path)
        spec_flux = npz["flux"]
        spec_meta = pd.read_csv(meta_path)
    else:
        sess = requests.Session()
        flux_list = []
        meta_rows = []
        t0 = time.time()
        for k, row in enumerate(fetch_df.itertuples(), 1):
            obsid = str(row.obsid)
            url = f"https://www.lamost.org/dr12/v2.0/spectrum/fits/{obsid}"
            try:
                r = sess.get(url, timeout=30)
                r.raise_for_status()
                fg, ivg, fmeta = load_fits_bytes(r.content)
                rms, mad = continuum_match_distance(fg, tgt_f, mask)
                idx_m = measure_indices(fg)
                flux_list.append(fg)
                rec = {
                    "obsid": obsid,
                    "source_id": int(row.source_id),
                    "roles": row.roles,
                    "d_pc": float(row.d_pc),
                    "M_G": float(row.M_G),
                    "M_BP": float(row.M_BP),
                    "M_RP": float(row.M_RP),
                    "M_J": float(row.M_J),
                    "M_H": float(row.M_H),
                    "M_K": float(row.M_K),
                    "M_W1": float(row.M_W1) if np.isfinite(row.M_W1) else np.nan,
                    "M_W2": float(row.M_W2) if np.isfinite(row.M_W2) else np.nan,
                    "bp_rp": float(row.bp_rp),
                    "G_K": float(row.G_K),
                    "J_K": float(row.J_K),
                    "teff": float(row.teff),
                    "m_h": float(row.m_h),
                    "zeta": float(row.zeta),
                    "tio5": float(row.tio5),
                    "cah2": float(row.cah2),
                    "cah3": float(row.cah3),
                    "na": float(row.na),
                    "ewha": float(row.ewha),
                    "snri": float(row.snri),
                    "ruwe": float(row.ruwe),
                    "non_single_star": int(row.non_single_star),
                    "ipd_fmp": float(row.ipd_frac_multi_peak),
                    "spec_rms": rms,
                    "spec_mad": mad,
                    "sha256_fits": hashlib.sha256(r.content).hexdigest()[:16],
                    **idx_m,
                }
                meta_rows.append(rec)
            except Exception as e:
                print(f"  [warn] obsid={obsid} failed: {e}", flush=True)
            if k % 25 == 0 or k == len(fetch_df):
                print(f"  fetched {k}/{len(fetch_df)} ({len(flux_list)} ok) in {time.time()-t0:.1f}s", flush=True)
            time.sleep(0.25)

        spec_flux = np.vstack(flux_list).astype(np.float32)
        spec_meta = pd.DataFrame(meta_rows)
        np.savez_compressed(cube_path, wgrid=WGRID.astype(np.float32), target_flux=tgt_f, target_ivar=tgt_iv, flux=spec_flux)
        spec_meta.to_csv(meta_path, index=False)
        print(f"Saved {cube_path} ({cube_path.stat().st_size/1e6:.2f} MB) and {meta_path}", flush=True)

    # Analyze the closest PIXEL-LEVEL empirical spectral twins of EPIC 211904757!
    tw = spec_meta[spec_meta["roles"].str.contains("twin_cand")].sort_values("spec_mad").copy()
    print(f"\n=== PIXEL-LEVEL SPECTRAL TWIN ANALYSIS (N_fetched={len(tw)}) ===")
    print("Top 15 closest pixel-level spectral twins (continuum-normalized 6050-8820 A):")
    cols_show = ["obsid", "d_pc", "spec_mad", "spec_rms", "M_K", "M_G", "bp_rp", "G_K", "J_K", "m_h", "zeta", "ruwe", "non_single_star"]
    print(tw[cols_show].head(15).to_string(index=False))

    # Compare target vs top-25 and top-40 closest pixel-level spectral twins
    summary = {"target": {
        "M_K": float(target["M_K"]), "M_G": float(target["M_G"]),
        "bp_rp": float(target["bp_rp"]), "G_K": float(target["G_K"]),
        "J_K": float(target["J_K"]), "m_h": float(target["m_h"]), "zeta": float(target["zeta"]),
    }}
    for ntop in [20, 30, 50]:
        sub = tw.head(ntop)
        sub_c = sub[(sub["ruwe"] < 1.2) & (sub["non_single_star"] == 0) & (sub["ipd_fmp"] == 0)]
        sub_b = sub[(sub["ruwe"] >= 1.4) | (sub["non_single_star"] > 0)]
        print(f"\n--- Top {ntop} pixel-level spectral twins (MAD <= {sub['spec_mad'].max()*100:.2f}%) ---")
        print(f"  ALL (N={len(sub)}): M_K med={sub['M_K'].median():.3f} (q16={sub['M_K'].quantile(0.16):.3f}, q84={sub['M_K'].quantile(0.84):.3f}), "
              f"target pct={np.mean(sub['M_K']<=target['M_K'])*100:.1f}% | M_G med={sub['M_G'].median():.3f} (target pct={np.mean(sub['M_G']<=target['M_G'])*100:.1f}%)")
        print(f"  ALL colors: BP-RP med={sub['bp_rp'].median():.3f} (tgt={target['bp_rp']:.3f}), G-K med={sub['G_K'].median():.3f} (tgt={target['G_K']:.3f}), "
              f"J-K med={sub['J_K'].median():.3f} (tgt={target['J_K']:.3f}), m_h med={sub['m_h'].median():+.3f} (tgt={target['m_h']:+.3f})")
        if len(sub_c) >= 5:
            print(f"  Low-RUWE/NSS=0 subset (N={len(sub_c)}): M_K med={sub_c['M_K'].median():.3f} (q16={sub_c['M_K'].quantile(0.16):.3f}, q84={sub_c['M_K'].quantile(0.84):.3f}), "
                  f"M_G med={sub_c['M_G'].median():.3f}, target delta_M_K={target['M_K']-sub_c['M_K'].median():+.3f} mag")
        if len(sub_b) >= 3:
            print(f"  High-RUWE/NSS>0 binaries (N={len(sub_b)}): M_K med={sub_b['M_K'].median():.3f} (q16={sub_b['M_K'].quantile(0.16):.3f}, q84={sub_b['M_K'].quantile(0.84):.3f}), "
                  f"M_G med={sub_b['M_G'].median():.3f}")
        summary[f"top{ntop}"] = {
            "max_mad_pct": float(sub["spec_mad"].max() * 100),
            "all_M_K_q16_50_84": [float(sub["M_K"].quantile(p)) for p in (0.16, 0.5, 0.84)],
            "all_M_G_q16_50_84": [float(sub["M_G"].quantile(p)) for p in (0.16, 0.5, 0.84)],
            "target_M_K_pct": float(np.mean(sub["M_K"] <= target["M_K"]) * 100),
            "clean_N": int(len(sub_c)),
            "clean_M_K_q16_50_84": [float(sub_c["M_K"].quantile(p)) for p in (0.16, 0.5, 0.84)] if len(sub_c) >= 5 else [],
            "clean_bprp_med": float(sub_c["bp_rp"].median()) if len(sub_c) >= 5 else None,
            "clean_mh_med": float(sub_c["m_h"].median()) if len(sub_c) >= 5 else None,
        }

    (OUT_DIR / "step3_spectral_twins.json").write_text(json.dumps(summary, indent=2))
    print("\nSaved sed211/results/step3_spectral_twins.json")


if __name__ == "__main__":
    main()
