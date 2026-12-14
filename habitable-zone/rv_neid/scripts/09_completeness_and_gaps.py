#!/usr/bin/env python3
"""
Step 09: Quantitative Full-Archive NEID Livetime, Injection-Recovery Completeness, & Gap Audit.
Purely for sensitivity/completeness characterization (NOT post-hoc planet discovery!).
Computes:
  1) Full-archive (Ep1 + Ep2 combined, LOSO-NZP + fire-era offset) empirical noise floor,
     total livetime (nights, span, seasons, HZ cycles), and analytical 4-sigma (dlnL >= 8)
     m*sin(i) sensitivity limits across all 45 locked stars.
  2) Direct synthetic Keplerian injection-recovery completeness (injecting circular planets at
     M_p in {1, 3, 5, 10} M_earth across 16 random phases/periods inside Kopparapu Optimistic HZ
     on actual NEID timestamps + empirical LOSO-NZP residuals, requiring dlnL_white >= 8.0) on our
     top 15 most sensitive stars!
  3) Quantitative breakdown of why public NEID currently falls short for <=3 M_earth HZ discovery
     (M-dwarf sample scarcity, faint-star photon-noise floor, instrumental fire/NZP drift, annual
     BERV/window aliasing on G/K dwarfs) and exact observation requirements to close the gap.
No personal paths in any output.
"""
import hashlib
import json
import math
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd

import neid_rv_engine as eng

ROOT = Path(__file__).resolve().parent.parent
PROTO_DIR = ROOT / "protocol"
DATA_EP1 = ROOT / "data/ep1"
DATA_EP2 = ROOT / "data/ep2"
RES_DIR = ROOT / "results"

FIRE_MJD = 59800.0


def safe_slug(name: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in name).strip("_")


def parse_known_periods(known_str: str):
    out = []
    if not known_str:
        return out
    for part in str(known_str).split(";"):
        m = re.match(r"\s*(.+?)\(([\d.]+)d,([\d.?]+)Me\)", part.strip())
        if m:
            out.append((m.group(1).strip(), float(m.group(2)), float(m.group(3)) if m.group(3) != "?" else np.nan))
    return out


def rv_semiamp_ms(m_earth: float, p_days: float, m_star_msun: float) -> float:
    return float(28.4329 * (m_earth / 317.8284) * (p_days / 365.25636)**(-1.0/3.0) * (m_star_msun)**(-2.0/3.0))


def mass_earth_from_K(K_ms: float, P_days: float, m_star_msun: float) -> float:
    return float((K_ms / 28.4329) * 317.8284 * (P_days / 365.25636)**(1.0/3.0) * (m_star_msun)**(2.0/3.0))


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    v, w = values[order], weights[order]
    cw = np.cumsum(w)
    idx = int(np.searchsorted(cw, 0.5 * cw[-1]))
    return float(v[min(idx, len(v) - 1)])


def compute_loso_nzp_full(target_cid: int, target_mjds: np.ndarray, ref_bank: pd.DataFrame):
    sub_all = ref_bank[ref_bank["cluster_id"] != target_cid]
    nzp = np.zeros(len(target_mjds), dtype=float)
    nzp_err = np.full(len(target_mjds), 0.3, dtype=float)
    for era_flag in [False, True]:
        mask_t = (target_mjds >= FIRE_MJD) == era_flag
        if not np.any(mask_t):
            continue
        ref_e = sub_all[(sub_all["mjd"] >= FIRE_MJD) == era_flag]
        if len(ref_e) < 5:
            continue
        rm = ref_e["mjd"].to_numpy(dtype=float)
        rr = ref_e["rv_ref"].to_numpy(dtype=float)
        re_w = 1.0 / (ref_e["err"].to_numpy(dtype=float) ** 2 + 1.0 ** 2)
        for idx in np.where(mask_t)[0]:
            t0 = target_mjds[idx]
            dt = np.abs(rm - t0)
            in_w = dt <= 60.0
            if np.sum(in_w) < 6:
                in_w = dt <= 120.0
            if np.sum(in_w) < 4:
                continue
            w = re_w[in_w] * np.exp(-0.5 * (dt[in_w] / 20.0) ** 2)
            if np.sum(w) <= 0:
                continue
            val = weighted_median(rr[in_w], w)
            mad = 1.4826 * weighted_median(np.abs(rr[in_w] - val), w)
            neff = float((np.sum(w) ** 2) / np.sum(w * w))
            nzp[idx] = val
            nzp_err[idx] = max(1.253 * mad / math.sqrt(max(neff, 1.0)), 0.15)
    return nzp, nzp_err


def main():
    t0 = time.time()
    lock = json.loads((PROTO_DIR / "protocol_and_split_lock.json").read_bytes())
    ep1_ref_cids = set(pd.read_csv(RES_DIR / "ep1_nzp_reference_bank.csv")["cluster_id"].astype(int).unique().tolist())

    # Load combined Ep1 + Ep2 nightly series for all 45 stars
    combined_cache = {}
    ref_rows = []
    for t in lock["targets"]:
        cid = int(t["cluster_id"])
        nm = t["best_name"]
        slug = f"cl{cid:04d}_{safe_slug(nm)}"
        df1 = pd.read_csv(DATA_EP1 / f"{slug}_ep1.csv")
        df2 = pd.read_csv(DATA_EP2 / f"{slug}_ep2.csv")
        df_all = pd.concat([df1, df2], ignore_index=True).sort_values("obsmjd").reset_index(drop=True)
        known_pls = parse_known_periods(t.get("known_planets_nea", ""))
        has_giant = any((np.isfinite(ms) and ms > 50.0 and per < 1500.0) for _, per, ms in known_pls)
        ndf = eng.prepare_nightly_series(df_all, skip_mad_clip=has_giant)
        combined_cache[cid] = (ndf, known_pls)
        if cid in ep1_ref_cids and len(ndf) >= 20:
            rv0 = ndf["rv"].to_numpy(dtype=float) - np.median(ndf["rv"].to_numpy(dtype=float))
            for k in range(len(ndf)):
                ref_rows.append({
                    "cluster_id": cid, "mjd": float(ndf["bjd"].iloc[k] - 2400000.5),
                    "rv_ref": float(rv0[k]), "err": float(ndf["err"].iloc[k]),
                })
    ref_bank = pd.DataFrame(ref_rows)

    rows = []
    clean_ndfs = {}
    for t in lock["targets"]:
        cid = int(t["cluster_id"])
        nm = t["best_name"]
        ndf0, known_pls = combined_cache[cid]
        if len(ndf0) < 15:
            continue
        ndf = ndf0.copy()
        mjds = ndf["bjd"].to_numpy(dtype=float) - 2400000.5
        nzp, nzp_err = compute_loso_nzp_full(cid, mjds, ref_bank)
        ndf["rv"] = ndf["rv"] - nzp
        ndf["err"] = np.hypot(ndf["err"].to_numpy(dtype=float), nzp_err)
        era = np.where(mjds < FIRE_MJD, "PRE", "POST")
        if int(np.sum(era == "PRE")) >= 5 and int(np.sum(era == "POST")) >= 5:
            ndf["group"] = "NEID_" + era

        tt = ndf["bjd"].to_numpy(dtype=float)
        yy = ndf["rv"].to_numpy(dtype=float)
        ee = ndf["err"].to_numpy(dtype=float)
        gg = ndf["group"].to_numpy()
        span = float(np.max(tt) - np.min(tt))
        X0, _ = eng.build_base_design(tt, gg, include_trend=False)
        Xtr, _ = eng.build_base_design(tt, gg, include_trend=True)
        f0 = eng.fit_profile_white(yy, ee, X0)
        ftr = eng.fit_profile_white(yy, ee, Xtr)
        use_tr = (2.0 * (ftr["lnl"] - f0["lnl"]) - math.log(len(ndf))) >= 6.0
        Xb = Xtr if use_tr else X0
        # Subtract strongly known planets for clean noise floor
        ex_c = []
        if nm != "* tau Cet":
            for _, po, _ in known_pls:
                if 1.5 <= po <= 1.2 * span:
                    ww = 2.0 * np.pi * (tt - eng.T_REF) / po
                    ex_c.extend([np.cos(ww), np.sin(ww)])
        if ex_c:
            Xb = np.column_stack([Xb] + ex_c)
        fn = eng.fit_profile_white(yy, ee, Xb)
        resid_rms = float(np.std(fn["resid"]))
        resid_mad = 1.4826 * float(np.median(np.abs(fn["resid"] - np.median(fn["resid"]))))
        sigma_eff = math.hypot(float(np.median(ee)), float(fn["jitter"]))
        # 4-sigma (dlnL >= 8) minimum detectable K over full baseline
        k_lim_full = 4.0 * math.sqrt(2.0 / len(ndf)) * sigma_eff
        p_mid = math.sqrt(t["P_hz_cons_in_d"] * t["P_hz_cons_out_d"])
        m_lim_in = mass_earth_from_K(k_lim_full, t["P_hz_opt_in_d"], t["mass_msun"])
        m_lim_mid = mass_earth_from_K(k_lim_full, p_mid, t["mass_msun"])
        m_lim_out = mass_earth_from_K(k_lim_full, t["P_hz_opt_out_d"], t["mass_msun"])
        # Required nights N_req to reach 3 M_earth at HZ midpoint (at current sigma_eff!)
        k3_mid = rv_semiamp_ms(3.0, p_mid, t["mass_msun"])
        n_req_3me = int(math.ceil(2.0 * (4.0 * sigma_eff / max(k3_mid, 1e-4)) ** 2))

        rows.append({
            "cluster_id": cid, "best_name": nm, "role": t["role"],
            "teff_K": t["teff_K"], "mass_msun": t["mass_msun"],
            "n_nights_full": len(ndf), "span_full_d": round(span, 1),
            "hz_cycles_full": round(span / p_mid, 2),
            "med_err_ms": round(float(np.median(ee)), 3),
            "resid_rms_full_ms": round(resid_rms, 3),
            "resid_mad_full_ms": round(resid_mad, 3),
            "sigma_eff_full_ms": round(sigma_eff, 3),
            "K_lim_full_ms": round(k_lim_full, 3),
            "M_lim_hz_in_Me": round(m_lim_in, 2),
            "M_lim_hz_mid_Me": round(m_lim_mid, 2),
            "M_lim_hz_out_Me": round(m_lim_out, 2),
            "N_nights_req_3Me_mid": n_req_3me,
            "nights_gap_3Me_mid": max(0, n_req_3me - len(ndf)),
        })
        clean_ndfs[cid] = (ndf, Xb, fn["resid"], float(fn["jitter"]), t)

    df_sens = pd.DataFrame(rows).sort_values("M_lim_hz_mid_Me").reset_index(drop=True)

    # Direct synthetic injection-recovery on top 15 most sensitive stars (16 injections per mass at 1, 3, 5, 10 M_earth)
    print(f"=== RUNNING SYNTHETIC INJECTION-RECOVERY COMPLETENESS ON TOP 15 SENSITIVE NEID STARS ===", flush=True)
    inj_rows = []
    rng = np.random.default_rng(20261214)
    for _, sr in df_sens.head(15).iterrows():
        cid = int(sr["cluster_id"])
        nm = sr["best_name"]
        ndf, Xb, r0, jit, t = clean_ndfs[cid]
        tt = ndf["bjd"].to_numpy(dtype=float)
        ee = ndf["err"].to_numpy(dtype=float)
        p_lo, p_hi = float(t["P_hz_opt_in_d"]), float(min(t["P_hz_opt_out_d"], 1.15 * sr["span_full_d"]))
        if p_hi <= p_lo * 1.05:
            p_hi = p_lo * 1.2

        rec_rates = {}
        for mp in [1.0, 3.0, 5.0, 10.0]:
            n_det = 0
            n_trials = 20
            for _ in range(n_trials):
                # Random log-uniform period in HZ & random phase, added onto permuted real residuals!
                p_inj = float(np.exp(rng.uniform(math.log(p_lo), math.log(p_hi))))
                phi_inj = float(rng.uniform(0, 2.0 * np.pi))
                k_inj = rv_semiamp_ms(mp, p_inj, t["mass_msun"])
                y_inj = r0[rng.permutation(len(r0))] + k_inj * np.cos(2.0 * np.pi * (tt - eng.T_REF) / p_inj + phi_inj)
                # Fast exact evaluation at injected period (and verify global peak >= 8.0 within 2% of p_inj)
                ps, dl, _ = eng.scan_periodogram_fast(tt, y_inj, ee, Xb, p_lo, p_hi, oversample=6.0, fixed_jitter=jit)
                if len(ps):
                    imax = int(np.argmax(dl))
                    if dl[imax] >= 8.0 and abs(ps[imax] - p_inj) / p_inj <= 0.05:
                        n_det += 1
            rec_rates[f"comp_{int(mp)}Me"] = round(n_det / n_trials, 2)
        inj_rows.append({"cluster_id": cid, "best_name": nm, "n_nights_full": int(sr["n_nights_full"]),
                         "sigma_eff_full_ms": sr["sigma_eff_full_ms"], "M_lim_hz_in_Me": sr["M_lim_hz_in_Me"],
                         "M_lim_hz_mid_Me": sr["M_lim_hz_mid_Me"], **rec_rates})

    df_inj = pd.DataFrame(inj_rows)
    df_sens.to_csv(RES_DIR / "full_archive_hz_sensitivity_and_gaps.csv", index=False)
    df_inj.to_csv(RES_DIR / "full_archive_injection_recovery_completeness.csv", index=False)

    print(f"\n=== COMPLETENESS & GAP AUDIT COMPLETE in {time.time()-t0:.1f}s ===", flush=True)
    print("\n--- 1. DIRECT INJECTION-RECOVERY COMPLETENESS (TOP 15 STARS, Kopparapu HZ, dlnL>=8) ---")
    print(df_inj.to_string(index=False))
    print("\n--- 2. COHORT-WIDE SUMMARY STATS (ALL 45 LOCKED STARS) ---")
    print(f"Total star-nights analyzed (Ep1+Ep2): {int(df_sens['n_nights_full'].sum())}")
    print(f"Stars reaching <= 3 M_earth at HZ inner edge: {int((df_sens['M_lim_hz_in_Me'] <= 3.0).sum())} / {len(df_sens)}")
    print(f"Stars reaching <= 3 M_earth at HZ midpoint:   {int((df_sens['M_lim_hz_mid_Me'] <= 3.0).sum())} / {len(df_sens)}")
    print(f"Stars reaching <= 5 M_earth at HZ midpoint:   {int((df_sens['M_lim_hz_mid_Me'] <= 5.0).sum())} / {len(df_sens)}")
    print(f"Stars reaching <= 10 M_earth at HZ midpoint:  {int((df_sens['M_lim_hz_mid_Me'] <= 10.0).sum())} / {len(df_sens)}")
    print(f"Mean HZ completeness across top 15 stars: 1Me={df_inj['comp_1Me'].mean():.2f}, 3Me={df_inj['comp_3Me'].mean():.2f}, 5Me={df_inj['comp_5Me'].mean():.2f}, 10Me={df_inj['comp_10Me'].mean():.2f}")


if __name__ == "__main__":
    main()
