#!/usr/bin/env python3
"""Prong E: Extended Unsearched ESO Phase 3 ESPRESSO Pool (2018 through April 2026)
Covers ALL remaining >=24-night ESO Phase 3 ESPRESSO dwarfs (M, K, and late-G <=1.05 Msun,
including 25 previously Gaia-unmatched clusters like Barnard's Star, GJ 887 / HD 217987, G 271-162,
L 273-106, LP 469-67, plus 2024-2026 post-DACE ESPRESSO stars) not in $PREV, rv_neon, or Prong B!

Strict blindness:
- Midpoint split_mjd computed purely from eso_p3_espresso_meta.parquet timestamps.
- ONLY Epoch 1 (t_min < split_mjd) primary headers fetched via dataportal.eso.org Range requests.
- Epoch 2 (t_min >= split_mjd) remains strictly unretrieved until SHA-256 seal_prongE.json.
"""
import json
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
import importlib.util

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
LOCKS = ROOT / "locks"
EP1_DIR = DATA / "prongE_ep1_only"
EP1_DIR.mkdir(parents=True, exist_ok=True)
RV_NEON = ROOT.parent / "rv_neon"

VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

spec = importlib.util.spec_from_file_location("s03", Path(__file__).resolve().parent / "03_prongA_harps_discovery.py")
s03 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s03)


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    lines = [ln for ln in text.splitlines() if not ln.startswith("#") and ln.strip() != ""]
    if len(lines) < 3:
        return pd.DataFrame()
    header = [c.strip() for c in lines[0].split("\t")]
    data_lines = [p for ln in lines[3:] if len(p := [x.strip() for x in ln.split("\t")]) == len(header)]
    return pd.DataFrame(data_lines, columns=header) if data_lines else pd.DataFrame()


def lookup_gaia_dwarf(ra: float, dec: float, name: str):
    """Query VizieR CfA Gaia DR3 for missing stellar parameters; return (mass, rad, teff, src) or NaNs."""
    nm_low = name.lower().replace(" ", "")
    if "barnard" in nm_low:
        return 0.162, 0.187, 3195.0, "Lit_Barnard"
    if "hd217987" in nm_low or "gj887" in nm_low:
        return 0.489, 0.471, 3688.0, "Lit_GJ887"
    if any(tok in nm_low for tok in ["qso", "wd0", "gaia_bh", "he0107"]):
        return np.nan, np.nan, np.nan, "Excluded_NonDwarf"
    try:
        r = requests.get(
            VIZIER_URL,
            params={
                "-source": "I/355/gaiadr3",
                "-c": f"{ra:.6f} {dec:+.6f}",
                "-c.rs": "30",
                "-out": "Gmag,BP-RP,Plx,Teff",
                "-out.max": "5",
            },
            timeout=20,
        )
        g = parse_vizier_tsv(r.text)
        if len(g):
            g["Gmag"] = pd.to_numeric(g["Gmag"], errors="coerce")
            g["Plx"] = pd.to_numeric(g["Plx"], errors="coerce")
            g["Teff"] = pd.to_numeric(g["Teff"], errors="coerce")
            g = g.dropna(subset=["Gmag", "Plx"])
            g = g[g["Plx"] > 0.5].sort_values("Gmag")
            if len(g):
                row = g.iloc[0]
                mg = float(row["Gmag"]) + 5.0 * np.log10(float(row["Plx"]) / 100.0)
                if mg < 3.5 or mg > 15.5:
                    return np.nan, np.nan, np.nan, f"NonMS_MG={mg:.1f}"
                mg_grid = np.array([3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5, 13.5, 14.5])
                m_grid  = np.array([1.15, 1.00, 0.87, 0.74, 0.63, 0.54, 0.45, 0.34, 0.23, 0.16, 0.12, 0.09])
                r_grid  = np.array([1.22, 1.01, 0.85, 0.72, 0.61, 0.53, 0.44, 0.34, 0.24, 0.18, 0.14, 0.11])
                t_grid  = np.array([6100, 5750, 5250, 4650, 4050, 3720, 3530, 3370, 3200, 3050, 2920, 2800])
                mass = float(np.interp(mg, mg_grid, m_grid))
                rad = float(np.interp(mg, mg_grid, r_grid))
                teff = float(row["Teff"]) if pd.notna(row["Teff"]) and 2600 < float(row["Teff"]) < 6500 else float(np.interp(mg, mg_grid, t_grid))
                return mass, rad, teff, "GaiaDR3_MG"
    except Exception:
        pass
    time.sleep(0.12)
    return np.nan, np.nan, np.nan, ""


def main():
    t0 = time.time()
    print("=== PRONG E: EXTENDED UNSEARCHED ESO PHASE 3 ESPRESSO (2018-APR 2026) ===", flush=True)
    esp = pd.read_parquet(DATA / "eso_p3_espresso_enriched.parquet")
    meta = pd.read_parquet(DATA / "eso_p3_espresso_meta.parquet")
    meta = meta[meta["t_min"] >= rve.ESPRESSO_SCIENCE_MJD_MIN].copy()
    meta["night"] = np.floor(meta["t_min"] + 0.5).astype(int)

    lockB_rows = json.loads((LOCKS / "prongB_temporal_lock.json").read_text())["stars"]
    scB = SkyCoord([s["ra_deg"] for s in lockB_rows] * u.deg, [s["dec_deg"] for s in lockB_rows] * u.deg)
    scE = SkyCoord(esp["ra_deg"].to_numpy() * u.deg, esp["dec_deg"].to_numpy() * u.deg)
    _, sepB, _ = scE.match_to_catalog_sky(scB)
    esp["in_prongB"] = sepB.arcsec < 60.0

    rem = esp[
        (esp["n_nights"] >= 24)
        & (~esp["in_prior_557"])
        & (~esp["in_prior_later_eso"])
        & (~esp["in_rv_neon_retrieved"])
        & (~esp["in_prongB"])
    ].copy().sort_values("n_nights", ascending=False).reset_index(drop=True)

    # Enrich missing params + compute exact metadata midpoint split_mjd
    pool_rows = []
    for r in rem.itertuples():
        name = str(r.target_name).strip() or str(r.eso_target).strip()
        mass, rad, teff, src = float(r.mass_est), float(r.rad_est), float(r.teff_est), str(r.param_src)
        if not (np.isfinite(mass) and np.isfinite(rad) and np.isfinite(teff)):
            mass, rad, teff, src = lookup_gaia_dwarf(float(r.ra_deg), float(r.dec_deg), name)
        if not (np.isfinite(mass) and np.isfinite(rad) and np.isfinite(teff)):
            continue
        if mass > 1.05 or teff > 5950.0:
            continue
        pin, pinc, poutc, pout = rve.kopparapu_hz(mass, rad, teff)

        # Match metadata rows within 45"
        cosd = max(np.cos(np.deg2rad(r.dec_deg)), 0.1)
        sub_m = meta[
            (np.abs(meta["s_dec"] - r.dec_deg) <= 0.02)
            & (np.abs(meta["s_ra"] - r.ra_deg) * cosd <= 0.02)
        ]
        if len(sub_m) == 0:
            continue
        sep = rve.angsep_arcsec(r.ra_deg, r.dec_deg, sub_m["s_ra"].to_numpy(), sub_m["s_dec"].to_numpy())
        sub_m = sub_m[sep <= 45.0]
        nights = np.sort(sub_m["night"].unique())
        if len(nights) < 24:
            continue
        mid = len(nights) // 2
        split_mjd = float(0.5 * (nights[mid - 1] + nights[mid]))
        n1 = int(np.sum(nights < split_mjd))
        n2 = int(np.sum(nights >= split_mjd))
        span1 = float(nights[n1 - 1] - nights[0])
        span2 = float(nights[-1] - nights[n1])
        if n1 < 12 or n2 < 12 or span1 < max(30.0, pin * 1.15):
            continue
        pool_rows.append({
            "star_id": name, "ra_deg": float(r.ra_deg), "dec_deg": float(r.dec_deg),
            "mass": mass, "rad": rad, "teff": teff, "param_src": src,
            "p_hz_in_opt": pin, "p_hz_in_cons": pinc, "p_hz_out_cons": poutc, "p_hz_out_opt": pout,
            "n_total_nights": int(len(nights)), "n_post2024": int(r.n_post2024),
            "n_ep1_meta": n1, "n_ep2_meta": n2, "split_mjd": split_mjd,
            "span_ep1_d": span1, "span_ep2_d": span2,
        })

    pool = pd.DataFrame(pool_rows).sort_values("n_total_nights", ascending=False).reset_index(drop=True)
    (LOCKS / "prongE_espresso_ext_lock.json").write_text(json.dumps({
        "pool_name": "ProngE_Extended_ESO_Phase3_ESPRESSO_2018_2026_Disjoint_Epochs",
        "n_stars": int(len(pool)),
        "blind_rule": "Midpoint split_mjd computed from ESO Phase 3 ObsCore metadata only. ONLY Epoch 1 (t_min < split_mjd) fetched via dataportal Range requests. Epoch 2 strictly unretrieved until SHA-256 seal.",
        "stars": pool.to_dict(orient="records"),
    }, indent=2))
    print(f"Locked Prong E extended ESPRESSO pool: {len(pool)} unsearched M/K/late-G dwarfs", flush=True)
    print(pool[["star_id", "mass", "teff", "param_src", "n_ep1_meta", "n_ep2_meta", "n_post2024", "split_mjd", "span_ep1_d"]].to_string(index=False), flush=True)

    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    # Extra recent 2024-2026 known periods not yet in older NEA snapshot (e.g. Barnard's Star b,c,d,e; GJ 887 b,c)
    EXTRA_KNOWN = {
        "name barnards star": [2.3402, 3.1533, 4.1244, 6.7392],
        "hd 217987": [9.262, 21.789],
    }

    peaks = []
    for s in pool.itertuples():
        safe = "".join(c if c.isalnum() else "_" for c in s.star_id).strip("_")
        cpath = EP1_DIR / f"{safe}_esop3_ep1.csv"
        raw = rve.fetch_eso_p3_ccf_series(
            "ESPRESSO", s.ra_deg, s.dec_deg, cpath,
            mjd_min=rve.ESPRESSO_SCIENCE_MJD_MIN,
            mjd_max=float(s.split_mjd) - 0.1,
            max_sep_arcsec=45.0, max_workers=4,
        )
        if len(raw) == 0:
            continue
        assert float(raw["bjd"].max()) < float(s.split_mjd) + 2400000.5, f"EP1 LEAKAGE on {s.star_id}!"
        d = rve.prep_eso_p3_ccf(raw)
        if len(d) < 12:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(25.0, s.p_hz_in_opt * 1.15):
            continue

        known_p = s03.get_known_periods(s.ra_deg, s.dec_deg, [s.star_id], nea, sc_nea, span)
        for kp_ex in EXTRA_KNOWN.get(s.star_id.lower().strip(), []):
            if not any(abs(kp_ex - k) / max(k, 1e-6) < 0.03 for k in known_p):
                known_p.append(kp_ex)
        X0 = rve.build_X0(d, t_ref, known_p)
        if len(d) <= X0.shape[1] + 5:
            continue
        y = d["rv"].to_numpy()
        err = d["err"].to_numpy()
        ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)

        p_lo = max(2.0, s.p_hz_in_opt * 0.90)
        p_hi = min(s.p_hz_out_opt * 1.10, 0.85 * span)
        if p_hi <= p_lo * 1.05:
            continue
        freqs = np.arange(1.0 / p_hi, 1.0 / p_lo, 1.0 / (10.0 * span))
        res_w = rve.vectorized_gls(t_rel, y, err, X0, freqs, sj0)
        if res_w is None:
            continue

        gp0, res_gp = None, None
        if len(d) >= 22 and sj0 >= 1.0:
            try:
                gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(15.0, 40.0, 90.0), maxiter=60)
                if gp0["ll"] > ll0 + 2.5:
                    res_gp = rve.gp_whitened_periodogram(t_rel, y, err, X0, freqs, gp0["params"])
            except Exception:
                gp0 = None

        cand_freqs = []
        for ii in np.argsort(res_w["dlnl_t"])[::-1]:
            fk = float(freqs[ii])
            if any(abs(fk - fp) < 1.8 / span for fp, _ in cand_freqs):
                continue
            if res_w["dlnl_t"][ii] < 6.5:
                break
            cand_freqs.append((fk, "white"))
            if len(cand_freqs) >= 3:
                break
        if res_gp is not None:
            n_g = 0
            for ii in np.argsort(res_gp["dlnl_gp"])[::-1]:
                fk = float(freqs[ii])
                if any(abs(fk - fp) < 1.8 / span for fp, _ in cand_freqs):
                    continue
                if res_gp["dlnl_gp"][ii] < 7.0:
                    break
                cand_freqs.append((fk, "gp_rot"))
                n_g += 1
                if n_g >= 2:
                    break

        for fk, src_mode in cand_freqs:
            pk = 1.0 / fk
            vet = s03.vet_discovery_peak(d, t_ref, known_p, fk, ll0, sj0, gp0=gp0)
            k_eff = vet["K_gp_ms"] if (src_mode == "gp_rot" and np.isfinite(vet["K_gp_ms"])) else vet["K_ms"]
            msini = rve.rv_amp_to_mearth(k_eff, pk, s.mass)
            kflag = rve.is_known_or_alias(pk, span, known_p)
            aflag = rve.check_common_alias(pk)
            in_opt = (s.p_hz_in_opt <= pk <= s.p_hz_out_opt)
            in_cons = (s.p_hz_in_cons <= pk <= s.p_hz_out_cons)
            rec = {
                "star_id": s.star_id, "ra_deg": s.ra_deg, "dec_deg": s.dec_deg,
                "mass": s.mass, "teff": s.teff, "n_ep1": len(d), "n_ep2_meta": s.n_ep2_meta,
                "n_post2024": s.n_post2024, "split_mjd": s.split_mjd, "span_ep1_d": span,
                "src_mode": src_mode, "P_cand": pk, "in_opt_hz": in_opt, "in_cons_hz": in_cons,
                "msini_me": msini, "known_flag": kflag, "alias_flag": aflag,
                "known_p": json.dumps(known_p),
                "gp_per": gp0["period_gp"] if gp0 else np.nan,
                **vet,
            }
            peaks.append(rec)
            if in_opt and kflag == "" and aflag == "" and msini <= 10.5 and (vet["dlnl_jit"] >= 6.8 or (np.isfinite(vet["dlnl_gp"]) and vet["dlnl_gp"] >= 6.8)):
                print(
                    f"  [ESP-E-{src_mode:6s}] {s.star_id:18s} (n1={len(d):3d} n2={s.n_ep2_meta:3d}) | P={pk:7.2f}d ({'CONS' if in_cons else 'OPT '}) M={msini:4.2f}Me K={k_eff:4.2f} "
                    f"| dlnL_w={vet['dlnl_jit']:5.1f} det={vet['dlnl_detrend']:5.1f} GP={vet['dlnl_gp']:5.1f} loo3={vet['dlnl_loo3']:5.1f} "
                    f"| ccf_p={vet['min_ccf_p']:.4f}({vet['min_ccf_col']}) cos={vet['half_cos_dphi']:+.2f}",
                    flush=True,
                )

    df_out = pd.DataFrame(peaks)
    if len(df_out):
        df_out["score"] = np.nanmax(np.column_stack([df_out["dlnl_jit"].fillna(0), df_out["dlnl_gp"].fillna(0)]), axis=1)
        df_out = df_out.sort_values("score", ascending=False).reset_index(drop=True)
    df_out.to_csv(REPORTS / "prongE_espresso_ext_ep1_peaks.csv", index=False)
    print(f"\nProng E extended ESPRESSO Epoch-1 discovery done in {time.time()-t0:.1f}s -> {len(df_out)} peaks saved.", flush=True)


if __name__ == "__main__":
    main()
