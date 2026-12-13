#!/usr/bin/env python3
"""Prong G: Remaining 72 Unsearched Sub-m/s HARPS M/K Dwarfs (Qi+2023 harps.parquet, >=50 nights, >=1000d span)
Strictly excluding ALL stars in $PREV (557-star search) and Prong A!

Strict blindness design:
1. Read ONLY timestamps + metadata (main_id_simbad, ra, dec, sp, plx, Kmag, mjd_obs — ZERO RVs!) to compute midpoint split_mjd.
2. Lock pool & split_mjd into rv_coord/locks/prongG_harps_temporal_lock.json.
3. For discovery, load ONLY Epoch 1 (mjd_obs < split_mjd, asserting max(mjd_obs) < split_mjd), fixing the rv_neon km/s->m/s unit bug.
   Epoch 2 (mjd_obs >= split_mjd) stays strictly unread until SHA-256 seal_prongG.json!
4. Run known-planet subtraction (NEA ps), white-noise GLS + celerite2 RotationTerm GP, CCF FWHM/BIS/Contrast/BERV vetting, LOO-3, and half-split coherence.
"""
import json
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
import importlib.util

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
REPORTS = ROOT / "reports"
LOCKS = ROOT / "locks"
PRIOR = Path(__import__('os').environ['PREV'])
PRIOR_RV = PRIOR / "data/rv"
RV_NEON = ROOT.parent / "rv_neon"

spec3 = importlib.util.spec_from_file_location("s03", Path(__file__).resolve().parent / "03_prongA_harps_discovery.py")
s03 = importlib.util.module_from_spec(spec3)
spec3.loader.exec_module(s03)


def mk_to_stellar(mk: float):
    """Mann+2019 / Pecaut & Mamajek empirical M_K -> (mass, rad, teff) for M/K dwarfs."""
    mk_g = np.array([3.3, 4.0, 4.6, 5.2, 5.8, 6.5, 7.2, 8.0, 9.0, 10.0])
    m_g  = np.array([0.88, 0.77, 0.67, 0.56, 0.45, 0.34, 0.24, 0.16, 0.11, 0.085])
    r_g  = np.array([0.86, 0.75, 0.65, 0.55, 0.45, 0.35, 0.26, 0.19, 0.14, 0.11])
    t_g  = np.array([5250, 4750, 4250, 3850, 3580, 3380, 3210, 3050, 2850, 2650])
    return float(np.interp(mk, mk_g, m_g)), float(np.interp(mk, mk_g, r_g)), float(np.interp(mk, mk_g, t_g))


def prep_harps_slice(sub: pd.DataFrame) -> pd.DataFrame:
    h = sub[
        np.isfinite(sub["drs_bjd"]) & np.isfinite(sub["drs_ccf_rvc"])
        & (np.abs(sub["drs_ccf_rvc"]) < 500.0) & (sub["drs_ccf_rvc"] != 0.0)
        & np.isfinite(sub["drs_dvrms"]) & (sub["drs_dvrms"] > 0.0) & (sub["drs_dvrms"] < 500.0)
    ].copy()
    if len(h) < 16:
        return pd.DataFrame()
    h["bjd"] = h["drs_bjd"]
    h["group"] = np.where(h["bjd"] < 2457170.0, "HARPS03", "HARPS15")
    # ALWAYS convert km/s -> m/s AFTER removing sentinel rows!
    h["rv_raw"] = (h["drs_ccf_rvc"] - float(h["drs_ccf_rvc"].median())) * 1000.0
    h["err_raw"] = h["drs_dvrms"]
    gc = h["group"].value_counts()
    h = h[h["group"].isin(gc[gc >= 4].index)].copy()
    if len(h) < 16:
        return pd.DataFrame()
    parts = []
    for grp, g in h.groupby("group"):
        g = g.copy()
        med_e = float(g["err_raw"].median())
        g = g[g["err_raw"] <= max(20.0, 5.0 * med_e)].copy()
        med0 = float(g["rv_raw"].median())
        g = g[np.abs(g["rv_raw"] - med0) <= 200.0].copy()
        for _ in range(2):
            if len(g) < 4:
                break
            med = float(g["rv_raw"].median())
            mad = 1.4826 * float(np.median(np.abs(g["rv_raw"] - med)))
            g = g[np.abs(g["rv_raw"] - med) <= 5.0 * max(mad, 3.0 * med_e, 10.0)].copy()
        if len(g) >= 4:
            parts.append(g)
    if not parts:
        return pd.DataFrame()
    h = pd.concat(parts, ignore_index=True)
    h["night"] = np.floor(h["bjd"]).astype(np.int64)
    rows = []
    for (grp, ng), g in h.groupby(["group", "night"], sort=True):
        w = 1.0 / np.maximum(g["err_raw"].to_numpy(), 0.2)**2
        ws = float(np.sum(w))
        rows.append({
            "group": grp,
            "bjd": float(np.sum(w * g["bjd"].to_numpy()) / ws),
            "rv": float(np.sum(w * g["rv_raw"].to_numpy()) / ws),
            "err": float(1.0 / np.sqrt(ws)),
            "ccf_fwhm": float(g["drs_ccf_fwhm"].mean()) if g["drs_ccf_fwhm"].notna().any() else np.nan,
            "ccf_bispan": float(g["drs_bis_span"].mean()) if g["drs_bis_span"].notna().any() else np.nan,
            "ccf_contrast": float(g["drs_ccf_contrast"].mean()) if g["drs_ccf_contrast"].notna().any() else np.nan,
            "berv": float(g["drs_berv"].mean()) if g["drs_berv"].notna().any() else np.nan,
        })
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    out["rv"] = out["rv"] - out["rv"].median()
    return out


def main():
    t0 = time.time()
    print("=== PRONG G: UNSEARCHED SUB-m/s HARPS M/K DWARFS BLIND EPOCH-1 DISCOVERY ===", flush=True)
    # 1) Metadata-only read (ZERO RV columns!)
    hp_m = pd.read_parquet(
        PRIOR_RV / "harps.parquet",
        columns=["main_id_simbad", "ra_simbad", "dec_simbad", "sp_type_simbad", "plx_simbad", "Kmag_simbad", "mjd_obs"],
    )
    hp_m["night"] = np.floor(hp_m["mjd_obs"] + 0.5).astype(np.int64)
    agg = hp_m.groupby("main_id_simbad").agg(
        ra=("ra_simbad", "median"), dec=("dec_simbad", "median"),
        sp=("sp_type_simbad", "first"), plx=("plx_simbad", "median"), kmag=("Kmag_simbad", "median"),
        n_nights=("night", "nunique"), mjd_min=("mjd_obs", "min"), mjd_max=("mjd_obs", "max"),
    ).reset_index().dropna(subset=["ra", "dec", "plx", "kmag"]).copy()
    agg["span_d"] = agg["mjd_max"] - agg["mjd_min"]
    agg["mk"] = agg["kmag"] + 5.0 * np.log10(np.maximum(agg["plx"], 0.1) / 100.0)

    prev = pd.read_csv(PRIOR / "results/rv_targets.csv")
    sc_prev = SkyCoord(prev["ra"].to_numpy() * u.deg, prev["dec"].to_numpy() * u.deg)
    lockA_ids = {s["harps_main_id"] for s in json.loads((LOCKS / "prongA_pool_lock.json").read_text())["stars"]}
    # Also exclude stars already searched in rv_neon Prong 2
    neon_p2 = set()
    p_n2 = RV_NEON / "reports/prong2_harps_discovery.csv"
    if p_n2.exists():
        df_n2 = pd.read_csv(p_n2)
        for c in ["main_id", "main_id_simbad", "star"]:
            if c in df_n2.columns:
                neon_p2.update(df_n2[c].dropna().astype(str).tolist())

    sc_h = SkyCoord(agg["ra"].to_numpy() * u.deg, agg["dec"].to_numpy() * u.deg)
    _, sep_p, _ = sc_h.match_to_catalog_sky(sc_prev)
    agg["in_prev"] = sep_p.arcsec < 60.0
    agg["in_prongA"] = agg["main_id_simbad"].isin(lockA_ids)
    agg["in_neon_p2"] = agg["main_id_simbad"].isin(neon_p2)

    is_mk = (agg["mk"] >= 3.5) & (agg["mk"] <= 11.0) & (~agg["sp"].fillna("").str.contains("III|IV"))
    un = agg[(~agg["in_prev"]) & (~agg["in_prongA"]) & is_mk & (agg["n_nights"] >= 50) & (agg["span_d"] >= 1000.0)].sort_values("n_nights", ascending=False)

    pool_rows = []
    for r in un.itertuples():
        sub_m = hp_m[hp_m["main_id_simbad"] == r.main_id_simbad]
        nights = np.sort(sub_m["night"].unique())
        mid = len(nights) // 2
        split_mjd = float(0.5 * (nights[mid - 1] + nights[mid]))
        n1 = int(np.sum(nights < split_mjd))
        n2 = int(np.sum(nights >= split_mjd))
        span1 = float(nights[n1 - 1] - nights[0])
        span2 = float(nights[-1] - nights[n1])
        mass, rad, teff = mk_to_stellar(float(r.mk))
        pin, pinc, poutc, pout = rve.kopparapu_hz(mass, rad, teff)
        if n1 < 25 or n2 < 25 or span1 < max(200.0, pin * 1.2):
            continue
        pool_rows.append({
            "main_id": str(r.main_id_simbad), "sp": str(r.sp), "ra_deg": float(r.ra), "dec_deg": float(r.dec),
            "mk": float(r.mk), "mass": mass, "rad": rad, "teff": teff,
            "p_hz_in_opt": pin, "p_hz_in_cons": pinc, "p_hz_out_cons": poutc, "p_hz_out_opt": pout,
            "n_ep1_meta": n1, "n_ep2_meta": n2, "split_mjd": split_mjd,
            "span_ep1_d": span1, "span_ep2_d": span2, "in_neon_p2": bool(r.in_neon_p2),
        })

    pool = pd.DataFrame(pool_rows).sort_values("n_ep1_meta", ascending=False).reset_index(drop=True)
    (LOCKS / "prongG_harps_temporal_lock.json").write_text(json.dumps({
        "pool_name": "ProngG_Unsearched_HARPS_MK_Dwarfs_Disjoint_Temporal_Epochs",
        "n_stars": int(len(pool)),
        "blind_rule": "Split midpoint computed from mjd_obs timestamps only. ONLY Epoch 1 (mjd_obs < split_mjd) loaded for discovery. Epoch 2 strictly unread until SHA-256 seal_prongG.json.",
        "stars": pool.to_dict(orient="records"),
    }, indent=2))
    print(f"Locked Prong G HARPS M/K pool: {len(pool)} stars (virgin not in rv_neon: {(~pool['in_neon_p2']).sum()})", flush=True)

    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    # Load ONLY Epoch 1 rows!
    split_map = dict(zip(pool["main_id"], pool["split_mjd"]))
    hp_all = pd.read_parquet(PRIOR_RV / "harps.parquet")
    hp_all = hp_all[hp_all["main_id_simbad"].isin(split_map)].copy()
    hp_ep1 = hp_all[hp_all["mjd_obs"] < hp_all["main_id_simbad"].map(split_map) - 0.05].copy()
    del hp_all

    peaks = []
    for s in pool.itertuples():
        sub = hp_ep1[hp_ep1["main_id_simbad"] == s.main_id]
        if len(sub) == 0:
            continue
        assert float(sub["mjd_obs"].max()) < float(s.split_mjd), f"LEAKAGE on {s.main_id}!"
        d = prep_harps_slice(sub)
        if len(d) < 22:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(150.0, s.p_hz_in_opt * 1.2):
            continue

        known_p = s03.get_known_periods(s.ra_deg, s.dec_deg, [s.main_id], nea, sc_nea, span)
        X0 = rve.build_X0(d, t_ref, known_p)
        if len(d) <= X0.shape[1] + 6:
            continue
        y = d["rv"].to_numpy()
        err = d["err"].to_numpy()
        ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)

        p_lo = max(3.0, s.p_hz_in_opt * 0.90)
        p_hi = min(s.p_hz_out_opt * 1.10, 0.85 * span)
        if p_hi <= p_lo * 1.05:
            continue
        freqs = np.arange(1.0 / p_hi, 1.0 / p_lo, 1.0 / (8.0 * span))
        if len(freqs) > 10000:
            freqs = np.linspace(1.0 / p_hi, 1.0 / p_lo, 10000)
        res_w = rve.vectorized_gls(t_rel, y, err, X0, freqs, sj0)
        if res_w is None:
            continue

        gp0, res_gp = None, None
        if 24 <= len(d) <= 220 and sj0 >= 1.2:
            try:
                gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(15.0, 40.0, 90.0), maxiter=50)
                if gp0["ll"] > ll0 + 3.0:
                    res_gp = rve.gp_whitened_periodogram(t_rel, y, err, X0, freqs, gp0["params"])
            except Exception:
                gp0 = None

        cand_freqs = []
        for ii in np.argsort(res_w["dlnl_t"])[::-1]:
            fk = float(freqs[ii])
            if any(abs(fk - fp) < 2.0 / span for fp, _ in cand_freqs):
                continue
            if res_w["dlnl_t"][ii] < 7.5:
                break
            cand_freqs.append((fk, "white"))
            if len(cand_freqs) >= 2:
                break
        if res_gp is not None:
            n_g = 0
            for ii in np.argsort(res_gp["dlnl_gp"])[::-1]:
                fk = float(freqs[ii])
                if any(abs(fk - fp) < 2.0 / span for fp, _ in cand_freqs):
                    continue
                if res_gp["dlnl_gp"][ii] < 8.0:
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
                "main_id": s.main_id, "sp": s.sp, "ra_deg": s.ra_deg, "dec_deg": s.dec_deg,
                "mass": s.mass, "teff": s.teff, "n_ep1": len(d), "n_ep2_meta": s.n_ep2_meta,
                "split_mjd": s.split_mjd, "span_ep1_d": span, "in_neon_p2": s.in_neon_p2,
                "src_mode": src_mode, "P_cand": pk, "in_opt_hz": in_opt, "in_cons_hz": in_cons,
                "msini_me": msini, "known_flag": kflag, "alias_flag": aflag,
                "known_p": json.dumps(known_p), "gp_per": gp0["period_gp"] if gp0 else np.nan,
                **vet,
            }
            peaks.append(rec)
            if in_opt and kflag == "" and aflag == "" and msini <= 10.5 and (vet["dlnl_jit"] >= 8.0 or (np.isfinite(vet["dlnl_gp"]) and vet["dlnl_gp"] >= 8.0)) and vet["min_ccf_p"] >= 0.01:
                print(
                    f"  [HARPS-{src_mode:6s}] {s.main_id:18s} (n1={len(d):3d} n2={s.n_ep2_meta:3d} n2p={int(s.in_neon_p2)}) | P={pk:7.2f}d ({'CONS' if in_cons else 'OPT '}) M={msini:4.2f}Me K={k_eff:4.2f} "
                    f"| dlnL_w={vet['dlnl_jit']:5.1f} det={vet['dlnl_detrend']:5.1f} GP={vet['dlnl_gp']:5.1f} loo3={vet['dlnl_loo3']:5.1f} "
                    f"| ccf_p={vet['min_ccf_p']:.4f}({vet['min_ccf_col']}) cos={vet['half_cos_dphi']:+.2f}",
                    flush=True,
                )

    df_out = pd.DataFrame(peaks)
    if len(df_out):
        df_out["score"] = np.nanmax(np.column_stack([df_out["dlnl_jit"].fillna(0), df_out["dlnl_gp"].fillna(0)]), axis=1)
        df_out = df_out.sort_values("score", ascending=False).reset_index(drop=True)
    df_out.to_csv(REPORTS / "prongG_harps_ep1_peaks.csv", index=False)
    print(f"\nProng G HARPS Epoch-1 discovery finished in {time.time()-t0:.1f}s -> {len(df_out)} peaks across {len(pool)} stars!", flush=True)


if __name__ == "__main__":
    main()
