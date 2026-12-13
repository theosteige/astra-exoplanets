#!/usr/bin/env python3
"""Prong B: ESPRESSO-Only Long-Baseline Disjoint Temporal-Epoch Discovery Search!
Selects ALL unsearched M & K dwarfs (mass <= 0.85 Msun, including coordinate-clustered
anonymous & previously unmatched stars resolved via VizieR CfA Gaia DR3) with
>= 28 post-commissioning ESPRESSO nights and >= 300 d span.

STRICT NETWORK-LEVEL BLINDNESS BY DESIGN:
  - Computes exact temporal split MJD (split_mjd) purely from metadata (zero RVs!),
    requiring >= 14 nights in Epoch 1 (< split_mjd) AND >= 14 nights in Epoch 2 (>= split_mjd).
  - Retrieves ONLY Epoch 1 RVs using server-side DACE filter `{"rjd": {"max": split_mjd - 0.1}}`
    (or ESO Phase 3 ADQL `t_min <= split_mjd - 0.1` when DACE lacks coverage).
  - Asserts `max(bjd) < split_mjd + 2400000.5` on every single downloaded file!
  - Epoch 2 RVs NEVER leave the remote DACE/ESO servers until AFTER cryptographic SHA-256 seal!"""
import io
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.stats import f as f_dist

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve
s03 = __import__("03_prongA_harps_discovery")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
LOCKS = ROOT / "locks"
EP1_DIR = DATA / "prongB_epoch1_only"
EP1_DIR.mkdir(parents=True, exist_ok=True)
PRIOR = Path(__import__('os').environ['PREV'])
RV_NEON = Path(__file__).resolve().parent.parent.parent / "rv_neon"
DACE_RC = PRIOR / "ref/anonymous"
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def resolve_gaia_params_vizier(ra: float, dec: float):
    """Resolve M_G, BP-RP, mass, rad, teff from VizieR CfA Gaia DR3 (I/355/gaiadr3) for unmatched stars."""
    try:
        r = requests.get(
            VIZIER_CFA,
            params={
                "-source": "I/355/gaiadr3",
                "-c": f"{ra:.5f} {dec:+.5f}",
                "-c.rs": "30",
                "-out.max": "5",
                "-out": "_r,Plx,Gmag,BP-RP,Teff",
                "-sort": "Gmag",
            },
            timeout=12,
        )
        lines = [l for l in r.text.splitlines() if l and not l.startswith("#") and not l.startswith("-")]
        if len(lines) < 3:
            return None
        df = pd.read_csv(io.StringIO("\n".join([lines[0]] + lines[2:])), sep="\t")
        for col in ["Plx", "Gmag", "BP-RP", "Teff"]:
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors="coerce")
        df = df.dropna(subset=["Plx", "Gmag", "BP-RP"])
        df = df[df["Plx"] > 2.0]
        if len(df) == 0:
            return None
        row = df.iloc[0]
        mg = float(row["Gmag"] + 5.0 * np.log10(row["Plx"] / 100.0))
        bprp = float(row["BP-RP"])
        # Main-sequence dwarf cut (reject giants/WDs): M_G >= 5.0 and BP-RP >= 1.05
        if mg < 5.0 or bprp < 1.05 or mg > 16.5:
            return None
        # Empirical Pecaut & Mamajek + Mann+19 M_G -> (Mass, Rad, Teff)
        mg_tab = np.array([5.0, 5.8, 6.5, 7.5, 8.2, 8.8, 9.5, 10.2, 11.0, 11.8, 12.6, 13.5, 14.5, 15.5])
        m_tab  = np.array([0.88, 0.80, 0.72, 0.62, 0.55, 0.48, 0.40, 0.32, 0.23, 0.17, 0.13, 0.105, 0.090, 0.080])
        r_tab  = np.array([0.85, 0.77, 0.70, 0.61, 0.54, 0.48, 0.41, 0.33, 0.25, 0.19, 0.15, 0.125, 0.110, 0.100])
        t_tab  = np.array([5200, 4650, 4250, 3900, 3700, 3550, 3400, 3270, 3130, 3000, 2880, 2750, 2600, 2450])
        return {
            "mass": float(np.interp(mg, mg_tab, m_tab)),
            "rad": float(np.interp(mg, mg_tab, r_tab)),
            "teff": float(np.interp(mg, mg_tab, t_tab)),
            "mg": mg, "bprp": bprp, "plx": float(row["Plx"]),
        }
    except Exception:
        return None


def build_prongB_pool() -> pd.DataFrame:
    dace_cl = pd.read_parquet(DATA / "dace_espresso_coord_clusters.parquet")
    eso_cl = pd.read_parquet(DATA / "eso_p3_espresso_enriched.parquet")
    eso_meta = pd.read_parquet(DATA / "eso_p3_espresso_meta.parquet")
    dace_meta = pd.read_parquet(DATA / "dace_espresso_all_meta.parquet")

    # Unsearched & strictly unretrieved ESPRESSO targets (>=28 nights, >=300d span)
    ue = eso_cl[(~eso_cl["in_prior_557"]) & (~eso_cl["in_prior_later_eso"]) & (~eso_cl["in_rv_neon_retrieved"])].copy()
    cand_e = ue[(ue["n_nights"] >= 28) & (ue["span_d"] >= 300.0)].copy().reset_index(drop=True)

    # Resolve missing stellar params via VizieR Gaia DR3 for any unmatched star!
    resolved_cache = DATA / "prongB_vizier_gaia_resolved.json"
    res_map = json.loads(resolved_cache.read_text()) if resolved_cache.exists() else {}
    for i, r in enumerate(cand_e.itertuples()):
        if pd.isna(r.mass_est):
            key = f"{r.ra_deg:.4f}_{r.dec_deg:.4f}"
            if key not in res_map:
                res_map[key] = resolve_gaia_params_vizier(r.ra_deg, r.dec_deg)
                time.sleep(0.15)
            gp = res_map[key]
            if gp is not None:
                cand_e.at[i, "mass_est"] = gp["mass"]
                cand_e.at[i, "rad_est"] = gp["rad"]
                cand_e.at[i, "teff_est"] = gp["teff"]
                cand_e.at[i, "param_src"] = "vizier_gaia"
                pin, pinc, poutc, pout = rve.kopparapu_hz(gp["mass"], gp["rad"], gp["teff"])
                cand_e.at[i, "p_hz_in_opt"] = pin
                cand_e.at[i, "p_hz_in_cons"] = pinc
                cand_e.at[i, "p_hz_out_cons"] = poutc
                cand_e.at[i, "p_hz_out_opt"] = pout
    resolved_cache.write_text(json.dumps(res_map, indent=2))

    # Filter to M & K dwarfs (mass <= 0.85 Msun)
    pool = cand_e[(cand_e["mass_est"] <= 0.85) & cand_e["p_hz_in_opt"].notna()].copy().reset_index(drop=True)

    # Match each star to DACE cluster name & compute exact metadata-only temporal split_mjd!
    sc_d = SkyCoord(dace_cl["ra_deg"].to_numpy() * u.deg, dace_cl["dec_deg"].to_numpy() * u.deg)
    sc_p = SkyCoord(pool["ra_deg"].to_numpy() * u.deg, pool["dec_deg"].to_numpy() * u.deg)
    idx, sep, _ = sc_p.match_to_catalog_sky(sc_d)

    rows = []
    eso_sci = eso_meta[eso_meta["t_min"] >= rve.ESPRESSO_SCIENCE_MJD_MIN].copy()
    eso_sci["night"] = np.floor(eso_sci["t_min"] + 0.5).astype(np.int64)
    dace_sci = dace_meta[dace_meta["obs_start_mjd"] >= rve.ESPRESSO_SCIENCE_MJD_MIN].copy()
    dace_sci["night"] = np.floor(dace_sci["obs_start_mjd"] + 0.5).astype(np.int64)

    for i, r in enumerate(pool.itertuples()):
        # Match DACE query target if within 60"
        d_target = ""
        n_dace_n = 0
        if sep[i].arcsec < 60.0:
            dc = dace_cl.iloc[idx[i]]
            d_target = str(dc["target_name"]).strip() or str(dc["target_catname"]).strip()
            n_dace_n = int(dc["n_esp_nights"])

        # Collect ALL post-commissioning unique nights from ESO P3 (and DACE) within 60"
        cosd = max(np.cos(np.deg2rad(r.dec_deg)), 0.1)
        m_e = (np.abs(eso_sci["s_dec"] - r.dec_deg) < 0.02) & (np.abs(eso_sci["s_ra"] - r.ra_deg) * cosd < 0.02)
        nights_eso = np.sort(eso_sci.loc[m_e, "night"].unique())
        m_d = (np.abs(dace_sci["dec_deg"] - r.dec_deg) < 0.02) & (np.abs(dace_sci["ra_deg"] - r.ra_deg) * cosd < 0.02)
        nights_dace = np.sort(dace_sci.loc[m_d, "night"].unique())

        # Prefer DACE if DACE alone has >= 32 nights & >= 300d span (fast, clean, full CCF+Halpha+Rhk!)
        # Otherwise use ESO Phase 3 (which extends through April 2026!)
        if len(nights_dace) >= 30 and (nights_dace[-1] - nights_dace[0]) >= 300 and d_target:
            src = "DACE"
            nights = nights_dace
            n_post_dace_eso = int(np.sum(nights_eso > nights_dace[-1] + 5))
        elif len(nights_eso) >= 28 and (nights_eso[-1] - nights_eso[0]) >= 300:
            src = "ESO_P3"
            nights = nights_eso
            n_post_dace_eso = 0
        else:
            continue

        # Exact midpoint split: Epoch 1 = first 50% of nights, Epoch 2 = last 50% of nights
        mid_idx = len(nights) // 2
        split_mjd = float(0.5 * (nights[mid_idx - 1] + nights[mid_idx]))
        n_ep1 = int(np.sum(nights < split_mjd))
        n_ep2 = int(np.sum(nights >= split_mjd))
        span_ep1 = float(nights[n_ep1 - 1] - nights[0]) if n_ep1 > 1 else 0.0
        span_ep2 = float(nights[-1] - nights[n_ep1]) if n_ep2 > 1 else 0.0
        if n_ep1 < 14 or n_ep2 < 14 or span_ep1 < 60.0:
            continue

        rows.append({
            "star_id": r.eso_target or d_target,
            "dace_target": d_target,
            "ep1_source": src,
            "ra_deg": float(r.ra_deg),
            "dec_deg": float(r.dec_deg),
            "mass": float(r.mass_est),
            "rad": float(r.rad_est),
            "teff": float(r.teff_est),
            "param_src": str(r.param_src),
            "p_hz_in_opt": float(r.p_hz_in_opt),
            "p_hz_in_cons": float(r.p_hz_in_cons),
            "p_hz_out_cons": float(r.p_hz_out_cons),
            "p_hz_out_opt": float(r.p_hz_out_opt),
            "n_total_nights": int(len(nights)),
            "n_ep1_meta": n_ep1,
            "n_ep2_meta": n_ep2,
            "n_extra_eso_post_dace": n_post_dace_eso,
            "split_mjd": split_mjd,
            "mjd_min": float(nights[0]),
            "mjd_max": float(nights[-1]),
            "span_ep1_d": span_ep1,
            "span_ep2_d": span_ep2,
            "n_nea_planets": int(r.n_nea_planets),
            "harps_main_id": str(r.harps_main_id),
            "n_harps_qi416": int(r.n_harps_qi416),
        })
    return pd.DataFrame(rows).sort_values("n_total_nights", ascending=False).reset_index(drop=True)


def main():
    t0 = time.time()
    pool = build_prongB_pool()
    lock = {
        "pool_name": "ProngB_Unsearched_ESPRESSO_Disjoint_Temporal_Epochs",
        "n_stars": int(len(pool)),
        "blind_rule": "ONLY Epoch 1 (MJD < split_mjd) fetched via server-side filter; Epoch 2 (MJD >= split_mjd) strictly unretrieved until after SHA-256 seal.",
        "stars": pool.to_dict(orient="records"),
    }
    (LOCKS / "prongB_temporal_lock.json").write_text(json.dumps(lock, indent=2))
    print(f"Locked Prong B ESPRESSO temporal-split pool: {len(pool)} unsearched M/K dwarfs "
          f"(DACE={(pool['ep1_source']=='DACE').sum()}, ESO_P3={(pool['ep1_source']=='ESO_P3').sum()})", flush=True)
    print(pool[["star_id", "ep1_source", "mass", "teff", "n_ep1_meta", "n_ep2_meta", "split_mjd", "span_ep1_d", "span_ep2_d", "n_nea_planets"]].head(35).to_string(index=False), flush=True)

    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    all_peaks = []
    for s in pool.itertuples():
        safe = "".join(c if c.isalnum() else "_" for c in s.star_id).strip("_")
        # STRICT SERVER-SIDE EPOCH-1-ONLY RETRIEVAL!
        if s.ep1_source == "DACE":
            cpath = EP1_DIR / f"{safe}_dace_ep1.parquet"
            if cpath.exists():
                raw = pd.read_parquet(cpath)
            else:
                try:
                    raw = dace.get_timeseries(
                        target=s.dace_target,
                        filters={"rjd": {"max": float(s.split_mjd) - 0.1}},
                        rv_sources=None,
                        sorted_by_instrument=False,
                        output_format="pandas",
                    )
                    if isinstance(raw, pd.DataFrame) and len(raw):
                        # STRICT BLINDNESS ASSERTION: zero Epoch 2 rows!
                        assert float(raw["rjd"].max()) < float(s.split_mjd), f"LEAKAGE DETECTED on {s.star_id}!"
                        raw.to_parquet(cpath, index=False)
                    else:
                        raw = pd.DataFrame()
                except Exception as e:
                    print(f"  [ERR DACE EP1] {s.star_id}: {e}", flush=True)
                    continue
                time.sleep(0.25)
            d = rve.clean_and_bin_dace(
                raw, s.ra_deg, s.dec_deg,
                inst_allow=["ESPRESSO18", "ESPRESSO19"],
                rjd_max=float(s.split_mjd) - 0.05,
            )
        else:
            cpath = EP1_DIR / f"{safe}_esop3_ep1.csv"
            raw = rve.fetch_eso_p3_ccf_series(
                "ESPRESSO", s.ra_deg, s.dec_deg, cpath,
                mjd_min=rve.ESPRESSO_SCIENCE_MJD_MIN,
                mjd_max=float(s.split_mjd) - 0.1,
                max_workers=3,
            )
            if len(raw):
                assert float(raw["bjd"].max()) < float(s.split_mjd) + 2400000.5, f"LEAKAGE DETECTED on {s.star_id}!"
            d = rve.prep_eso_p3_ccf(raw)

        if len(d) < 14:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(25.0, s.p_hz_in_opt * 1.25):
            continue

        known_p = s03.get_known_periods(s.ra_deg, s.dec_deg, [s.star_id, s.dace_target, s.harps_main_id], nea, sc_nea, span)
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
        df_step = 1.0 / (10.0 * span)
        freqs = np.arange(1.0 / p_hi, 1.0 / p_lo, df_step)

        res_w = rve.vectorized_gls(t_rel, y, err, X0, freqs, sj0)
        if res_w is None:
            continue

        gp0 = None
        res_gp = None
        if len(d) >= 24 and sj0 >= 1.2:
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
            ii = int(np.argmin(np.abs(freqs - fk)))
            zk = float(res_w["power"][ii])
            fap_hz = rve.baluev_fap(zk, float(freqs.max() - freqs.min()), span, len(d), X0.shape[1])
            vet = s03.vet_discovery_peak(d, t_ref, known_p, fk, ll0, sj0, gp0=gp0)
            k_eff = vet["K_gp_ms"] if (src_mode == "gp_rot" and np.isfinite(vet["K_gp_ms"])) else vet["K_ms"]
            msini = rve.rv_amp_to_mearth(k_eff, pk, s.mass)
            kflag = rve.is_known_or_alias(pk, span, known_p)
            aflag = rve.check_common_alias(pk)
            in_opt = (s.p_hz_in_opt <= pk <= s.p_hz_out_opt)
            in_cons = (s.p_hz_in_cons <= pk <= s.p_hz_out_cons)
            rec = {
                "star_id": s.star_id, "dace_target": s.dace_target, "ep1_source": s.ep1_source,
                "ra_deg": s.ra_deg, "dec_deg": s.dec_deg, "mass": s.mass, "teff": s.teff,
                "p_hz_in_opt": s.p_hz_in_opt, "p_hz_out_opt": s.p_hz_out_opt,
                "n_ep1_nights": len(d), "span_ep1_d": span, "split_mjd": s.split_mjd,
                "n_ep2_meta": int(s.n_ep2_meta), "n_extra_eso": int(s.n_extra_eso_post_dace),
                "src_mode": src_mode, "P_cand": pk, "in_opt_hz": in_opt, "in_cons_hz": in_cons,
                "msini_me": msini, "fap_hz": fap_hz, "known_flag": kflag, "alias_flag": aflag,
                "known_p": json.dumps(known_p),
                "gp_per": gp0["period_gp"] if gp0 else np.nan,
                "gp_dlnl_null": (gp0["ll"] - ll0) if gp0 else np.nan,
                **vet,
            }
            all_peaks.append(rec)
            if in_opt and kflag == "" and aflag == "" and msini <= 10.0 and (vet["dlnl_jit"] >= 6.8 or (np.isfinite(vet["dlnl_gp"]) and vet["dlnl_gp"] >= 6.8)):
                print(
                    f"  [{src_mode:6s}] {s.star_id:15s} ({s.ep1_source:6s} n1={len(d):2d} n2={s.n_ep2_meta:2d}) "
                    f"| P={pk:7.2f}d ({'CONS' if in_cons else 'OPT '}) M={msini:4.2f}Me K={k_eff:4.2f} "
                    f"| dlnL_w={vet['dlnl_jit']:5.1f} det={vet['dlnl_detrend']:5.1f} GP={vet['dlnl_gp']:5.1f} loo3={vet['dlnl_loo3']:5.1f} "
                    f"| ccf_p={vet['min_ccf_p']:.4f}({vet['min_ccf_col']}) cos={vet['half_cos_dphi']:+.2f}",
                    flush=True,
                )

    df_out = pd.DataFrame(all_peaks)
    if len(df_out):
        df_out["score"] = np.nanmax(np.column_stack([df_out["dlnl_jit"].fillna(0), df_out["dlnl_gp"].fillna(0)]), axis=1)
        df_out = df_out.sort_values("score", ascending=False).reset_index(drop=True)
    df_out.to_csv(REPORTS / "prongB_espresso_ep1_peaks.csv", index=False)
    print(f"\nProng B Epoch-1-only discovery finished in {time.time()-t0:.1f}s -> {len(df_out)} HZ peaks across {len(pool)} stars!", flush=True)


if __name__ == "__main__":
    main()
