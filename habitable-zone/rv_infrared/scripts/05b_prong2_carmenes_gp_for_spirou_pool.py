#!/usr/bin/env python3
"""Step 5b (100% LOCAL, ZERO network calls, ZERO SPIRou RVs opened!):
Run exact celerite2 RotationTerm GP + white-noise HZ planet search + 8-index activity vetting
+ half-split phase coherence on ALL CARMENES DR1 stars (>= 18 nights) in our 35-star deep public
CADC SPIRou M-dwarf pool (which have 400-1,586 strictly UNOPENED public SPIRou observations!)."""
import json
import math
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
REPORTS = ROOT / "reports"

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
import rv_engine as rve


def parse_known_periods(s: str) -> list[float]:
    if not isinstance(s, str) or not s.strip() or s.strip() == "[]":
        return []
    import re
    return [float(x) for x in re.findall(r"\(([0-9.]+)d\)", s)]


def main():
    pool = pd.read_csv(REPORTS / "prong2_spirou_mdwarf_metadata_pool.csv")
    carm_cat = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_catalog_hz.parquet")
    rv_all = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_rvs.parquet")
    known_json = json.loads((WORKSPACE / "rv_neon/data/strict_known_planets.json").read_text())

    p1_targets = {"GJ4333", "GJ3378", "Gl251", "GJ1002", "GJ1286", "GJ 486", "Gl411", "Gl15A", "Gl514", "Gl412A"}
    # Match pool rows with CARMENES DR1 (>= 18 nights) and NOT in Prong 1!
    sub = pool[(pool["n_obs"] >= 350) & (pool["span_d"] >= 400) & (pool["carmenes_id"].fillna("") != "") & (~pool["target_name"].isin(p1_targets))].copy().reset_index(drop=True)
    # Fix wide-binary crossmatch bug: Gl15B should use J00184+440 (GX/GQ And B, 0 planets), Gl725B should use J18427+596S!
    print(f"=== STEP 5B: LOCAL CARMENES DR1 GP HZ SCAN ON {len(sub)} DEEP SPIRou-COVERED M DWARFS ===", flush=True)

    peaks_all = []
    for row in sub.itertuples():
        cid = str(row.carmenes_id)
        sp_name = str(row.target_name)
        # Guard against wide-binary mismatch on Gl15B vs Gl15A and Gl725B vs Gl725A
        if sp_name == "Gl15B":
            cid = "J00184+440"
        elif sp_name == "Gl725A":
            cid = "J18427+596N"
        elif sp_name == "Gl725B":
            cid = "J18427+596S"
        elif sp_name == "Gl617B":
            cid = "J16167+672S"

        mcat = carm_cat[carm_cat["carmenes_id"] == cid]
        if len(mcat) == 0:
            continue
        s = mcat.iloc[0]
        d_raw = rv_all[rv_all["object"] == cid].copy()
        rv_col = "a_rv" if ("a_rv" in d_raw.columns and d_raw["a_rv"].notna().sum() >= 18) else "rv"
        err_col = "err_a_rv" if rv_col == "a_rv" else "err_rv"
        d_raw = d_raw.dropna(subset=["bjd", rv_col, err_col]).sort_values("bjd").reset_index(drop=True)
        if len(d_raw) < 18:
            continue
        med = float(np.median(d_raw[rv_col]))
        mad = 1.4826 * float(np.median(np.abs(d_raw[rv_col] - med)))
        d_raw = d_raw[np.abs(d_raw[rv_col] - med) <= max(5.0 * mad, 30.0)].reset_index(drop=True)
        d_raw["night"] = np.floor(d_raw["bjd"] - 2400000.0 + 0.5).astype(int)

        # Nightly bin
        act_cols = [c for c in ("dlw", "halpha", "nad1", "nad2", "ccf_fwhm", "ccf_bis", "ccf_contrast", "berv") if c in d_raw.columns]
        rows = []
        for ng, g in d_raw.groupby("night"):
            w = 1.0 / np.maximum(g[err_col].to_numpy(), 0.2) ** 2
            ws = float(np.sum(w))
            rec = {
                "bjd": float(np.sum(w * g["bjd"].to_numpy()) / ws),
                "rv": float(np.sum(w * g[rv_col].to_numpy()) / ws),
                "err": float(1.0 / np.sqrt(ws)),
                "group": "CARMENES",
            }
            for ac in act_cols:
                rec[ac] = float(np.nanmean(g[ac].to_numpy())) if g[ac].notna().any() else np.nan
            rows.append(rec)
        d = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
        if len(d) < 18:
            continue
        d["rv"] = d["rv"] - float(d["rv"].median())

        # Known planets for THIS exact star (from strict_known_planets.json, which has wide-binary guard!)
        kp_info = known_json.get(cid, [])
        known_p = [float(x["pl_orbper"]) for x in kp_info if x.get("pl_orbper") and float(x["pl_orbper"]) < 1000.0]
        # Also manually guard Gl 725 A/B recent planets (Gl 725 A b 11.22d, Gl 725 B b 4.77d & c 37.9d) and GJ 1151 c 389.7d
        if sp_name == "Gl725A" and not any(abs(p - 11.22) < 0.5 for p in known_p):
            known_p.append(11.22)
        if sp_name == "Gl725B":
            for pk in (4.77, 37.9):
                if not any(abs(p - pk) < 0.5 for p in known_p):
                    known_p.append(pk)
        if sp_name == "Gl15B":
            known_p = []  # GJ 15 A b/c are on A, not B!
        if sp_name == "Gl617B":
            known_p = []  # HD 147379 b is on A (J16167+672N), not B!

        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        y = d["rv"].to_numpy()
        err = d["err"].to_numpy()
        X0 = rve.build_X0(d, t_ref, known_p)

        ll0_w, sj0_w, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)
        gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(15.0, 40.0, 90.0), maxiter=60)

        p_in = float(s["p_hz_in_opt"])
        p_out = min(float(s["p_hz_out_opt"]), 0.75 * span)
        if not np.isfinite(p_in) or p_out <= p_in * 1.1:
            continue

        # Dense frequency grid across Kopparapu 2014 Optimistic HZ!
        df_step = 1.0 / (5.0 * span)
        f_min, f_max = 1.0 / p_out, 1.0 / p_in
        n_f = int(np.clip((f_max - f_min) / df_step, 200, 3000))
        freqs = np.linspace(f_min, f_max, n_f)
        gp_pg = rve.gp_whitened_periodogram(t_rel, y, err, X0, freqs, gp0["params"])
        dlnl_arr = gp_pg["dlnl_gp"]

        # Extract top 2 well-separated HZ peaks with dlnL_GP >= 5.5
        order_idx = np.argsort(dlnl_arr)[::-1]
        picked = []
        for idx in order_idx:
            if float(dlnl_arr[idx]) < 5.5:
                break
            f_c = float(freqs[idx])
            if any(abs(f_c - fp) < 1.5 / span for fp in picked):
                continue
            p_c = 1.0 / f_c
            # Skip known planets within 3%
            if any(abs(p_c - pk) / pk < 0.03 for pk in known_p):
                continue
            picked.append(f_c)

            # Exact joint GP refit + white fit + half-split + 8-index activity vet
            om = 2.0 * np.pi * f_c
            X1 = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
            ll1_w, sj1_w, b1_w, _ = rve.fit_profile_jitter_loglik(y, err, X1)
            gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"], 40.0), maxiter=60)
            dlnl_gp = float(gp1["ll"] - gp0["ll"])
            dlnl_w = float(ll1_w - ll0_w)
            A, B = float(gp1["beta"][-2]), float(gp1["beta"][-1])
            K = float(np.hypot(A, B))
            msini = rve.rv_amp_to_mearth(K, p_c, float(s["mass"]))

            # Activity vet at p_c
            mc, mp = "", 1.0
            for ac in act_cols:
                sub_a = d.dropna(subset=[ac])
                if len(sub_a) < 15 or sub_a[ac].std() <= 0:
                    continue
                ts = sub_a["bjd"].to_numpy() - t_ref
                vs = sub_a[ac].to_numpy()
                Xa0 = np.column_stack([np.ones_like(ts), ts / 365.25])
                Xa1 = np.column_stack([Xa0, np.cos(om * ts), np.sin(om * ts)])
                ba0 = np.linalg.lstsq(Xa0, vs, rcond=None)[0]
                ba1 = np.linalg.lstsq(Xa1, vs, rcond=None)[0]
                rss0, rss1 = float(np.sum((vs - Xa0 @ ba0)**2)), float(np.sum((vs - Xa1 @ ba1)**2))
                df2 = len(sub_a) - 4
                if df2 >= 5 and rss1 > 0:
                    pv = float(stats.f.sf(((rss0 - rss1) / 2.0) / (rss1 / df2), 2, df2))
                    if pv < mp:
                        mp, mc = pv, ac

            # Half-split phase coherence on white residuals (or raw)
            mid = len(d) // 2
            cos_dphi = np.nan
            if mid >= 10:
                b_h1 = np.linalg.lstsq(X1[:mid], y[:mid], rcond=None)[0]
                b_h2 = np.linalg.lstsq(X1[mid:], y[mid:], rcond=None)[0]
                p1_h = math.atan2(-b_h1[-1], b_h1[-2])
                p2_h = math.atan2(-b_h2[-1], b_h2[-2])
                cos_dphi = math.cos(p1_h - p2_h)

            prot_cat = float(s["p_rot"]) if pd.notna(s["p_rot"]) else np.nan
            prot_flag = ""
            if np.isfinite(prot_cat) and prot_cat > 0:
                for div, lbl in [(1, "Prot"), (2, "Prot/2"), (3, "Prot/3")]:
                    if abs(p_c - prot_cat / div) / (prot_cat / div) < 0.12:
                        prot_flag = lbl
                        break

            rec = {
                "spirou_target": sp_name, "carmenes_id": cid, "star_name": str(s["name"]),
                "n_spirou_obs": int(row.n_obs), "spirou_span_d": round(float(row.span_d), 1),
                "n_carm": int(len(d)), "mass": float(s["mass"]), "p_rot_cat": prot_cat,
                "P_cand": round(p_c, 4), "in_cons_hz": bool(float(s["p_hz_in_cons"]) <= p_c <= float(s["p_hz_out_cons"])),
                "K_gp": round(K, 2), "msini_me": round(msini, 2),
                "dlnl_w": round(dlnl_w, 2), "dlnl_gp": round(dlnl_gp, 2),
                "gp_per_d": round(float(gp0["period_gp"]), 1),
                "min_act_col": mc, "min_act_p": round(mp, 5),
                "cos_dphi": round(cos_dphi, 2) if np.isfinite(cos_dphi) else np.nan,
                "prot_flag": prot_flag,
            }
            peaks_all.append(rec)
            flag_str = f" [{prot_flag}]" if prot_flag else ""
            if dlnl_gp >= 6.5 and msini <= 12.0:
                print(
                    f"  PEAK {sp_name:14s} ({cid:11s} nC={len(d):3d} nSP={int(row.n_obs):4d}) | "
                    f"P={p_c:6.2f}d ({'CONS' if rec['in_cons_hz'] else 'OPT '}) M={msini:5.2f}Me K={K:4.2f} | "
                    f"dlnL_GP={dlnl_gp:5.2f} (W={dlnl_w:5.2f}, GP_P={gp0['period_gp']:.1f}d) | act={mc}:{mp:.4f} cos={rec['cos_dphi']:+.2f}{flag_str}",
                    flush=True,
                )
            if len(picked) >= 2:
                break

    df_p = pd.DataFrame(peaks_all).sort_values("dlnl_gp", ascending=False).reset_index(drop=True) if peaks_all else pd.DataFrame()
    df_p.to_csv(REPORTS / "prong2_carmenes_gp_hz_peaks_spirou_pool.csv", index=False)
    print(f"\nSaved reports/prong2_carmenes_gp_hz_peaks_spirou_pool.csv ({len(df_p)} peaks >= 5.5)", flush=True)


if __name__ == "__main__":
    main()
