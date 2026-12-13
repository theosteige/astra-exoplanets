#!/usr/bin/env python3
"""Prong F: Bright Northern M/K Dwarfs in California Legacy Survey (CLS, Rosenthal+2021)
Strictly excluding ALL stars in $PREV (557-star search + rv_search) and rv_neon!

Strict blindness design:
1. Read ONLY (CPS, Inst, BJD) metadata from cls6.parquet (ZERO RVel read!) to compute midpoint split_bjd.
2. Lock unsearched M/K dwarf pool (Mass <= 0.85, n_ep1 >= 25, n_ep2 >= 25) to rv_coord/locks/prongF_cls_northern_lock.json.
3. For discovery, filter strictly to BJD < split_bjd (Epoch 1 ONLY, asserting max(bjd) < split_bjd).
   Epoch 2 (BJD >= split_bjd, including independent APF & post-2011 HIRES) stays strictly unread until SHA-256 seal_prongF.json!
4. Run BOTH white-noise GLS and celerite2 RotationTerm GP-whitened HZ search (to find planets masked by stellar rotation in CLS's original white-noise search!) with known-planet subtraction and SVal chromospheric vetting.
"""
import json
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy import stats
import importlib.util

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
LOCKS = ROOT / "locks"
PRIOR = Path(__import__('os').environ['PREV'])
PRIOR_RV = PRIOR / "data/rv"
RV_NEON = ROOT.parent / "rv_neon"

spec = importlib.util.spec_from_file_location("s03", Path(__file__).resolve().parent / "03_prongA_harps_discovery.py")
s03 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s03)


def prep_cls_ep1(sub: pd.DataFrame, split_bjd: float) -> pd.DataFrame:
    d = sub[sub["BJD"] < split_bjd - 0.05].copy()
    if len(d) < 20:
        return pd.DataFrame()
    assert float(d["BJD"].max()) < split_bjd, "LEAKAGE DETECTED in Prong F!"
    d = d[np.isfinite(d["BJD"]) & np.isfinite(d["RVel"]) & np.isfinite(d["e_RVel"]) & (d["e_RVel"] > 0)].copy()
    d["group"] = "CLS_" + d["Inst"].fillna("k").astype(str)
    gc = d["group"].value_counts()
    d = d[d["group"].isin(gc[gc >= 4].index)].copy()
    if len(d) < 20:
        return pd.DataFrame()
    parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["e_RVel"].median())
        g = g[g["e_RVel"] <= max(25.0, 5.0 * med_e)].copy()
        for _ in range(2):
            if len(g) < 4:
                break
            med = float(g["RVel"].median())
            mad = 1.4826 * float(np.median(np.abs(g["RVel"] - med)))
            g = g[np.abs(g["RVel"] - med) <= 5.0 * max(mad, 3.0 * med_e, 10.0)].copy()
        if len(g) >= 4:
            parts.append(g)
    if not parts:
        return pd.DataFrame()
    d = pd.concat(parts, ignore_index=True)
    d["night"] = np.floor(d["BJD"]).astype(np.int64)
    rows = []
    for (grp, ng), g in d.groupby(["group", "night"], sort=True):
        w = 1.0 / np.maximum(g["e_RVel"].to_numpy(), 0.2)**2
        ws = float(np.sum(w))
        rows.append({
            "group": grp,
            "bjd": float(np.sum(w * g["BJD"].to_numpy()) / ws),
            "rv": float(np.sum(w * g["RVel"].to_numpy()) / ws),
            "err": float(1.0 / np.sqrt(ws)),
            "sval": float(g["SVal"].mean()) if g["SVal"].notna().any() else np.nan,
        })
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    out["rv"] = out["rv"] - out["rv"].median()
    return out


def check_sval_ep1(d: pd.DataFrame, t_ref: float, om: float) -> float:
    sub = d.dropna(subset=["sval"]).copy()
    vc = sub["group"].value_counts()
    sub = sub[sub["group"].isin(vc[vc >= 4].index)].copy()
    if len(sub) < sub["group"].nunique() + 6 or sub["sval"].std() <= 0:
        return 1.0
    ts = sub["bjd"].to_numpy() - t_ref
    vs = sub["sval"].to_numpy()
    X0 = rve.build_X0(sub, t_ref, [])
    X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
    b0, _, _, _ = np.linalg.lstsq(X0, vs, rcond=None)
    b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
    rss0 = float(np.sum((vs - X0 @ b0)**2))
    rss1 = float(np.sum((vs - X1 @ b1)**2))
    df2 = len(sub) - X1.shape[1]
    if df2 >= 3 and rss1 > 0:
        F = ((rss0 - rss1) / 2.0) / (rss1 / df2)
        return float(stats.f.sf(F, 2, df2))
    return 1.0


def main():
    t0 = time.time()
    print("=== PRONG F: BRIGHT NORTHERN CLS M/K DWARFS BLIND EPOCH-1 (WHITE + GP) DISCOVERY ===", flush=True)
    c2 = pd.read_parquet(PRIOR_RV / "cls2.parquet").rename(columns={"_RA": "ra_deg", "_DE": "dec_deg"})
    c2 = c2.dropna(subset=["ra_deg", "dec_deg", "Mass", "Rad", "Teff"]).copy()
    c2 = c2[(c2["Mass"] > 0.08) & (c2["Mass"] <= 0.85) & (c2["Teff"] > 2400) & (c2["Rad"] > 0.1)].copy()

    # Exclude ALL stars in $PREV 557-star search & rv_neon CLS
    prev = pd.read_csv(PRIOR / "results/rv_targets.csv")
    sc_prev = SkyCoord(prev["ra"].to_numpy() * u.deg, prev["dec"].to_numpy() * u.deg)
    sc_c2 = SkyCoord(c2["ra_deg"].to_numpy() * u.deg, c2["dec_deg"].to_numpy() * u.deg)
    _, sep_p, _ = sc_c2.match_to_catalog_sky(sc_prev)
    c2 = c2[sep_p.arcsec >= 60.0].copy()

    neon_cls = set()
    p_nc = RV_NEON / "reports/blind_holdout_cls_results.csv"
    if p_nc.exists():
        df_nc = pd.read_csv(p_nc)
        for col in df_nc.columns:
            if "cps" in col.lower() or "star" in col.lower():
                neon_cls.update(df_nc[col].dropna().astype(str).str.lower().tolist())
    # Also exclude stars already tested in Prong C (HIP115332, HD232979, HD1326)
    neon_cls.update(["hip115332", "232979", "1326"])
    c2 = c2[~c2["CPS"].astype(str).str.lower().isin(neon_cls)].copy()

    # Step 1: Timestamps ONLY (NO RVel!) to compute exact midpoint split_bjd
    c6_meta = pd.read_parquet(PRIOR_RV / "cls6.parquet", columns=["CPS", "Inst", "BJD"])
    c6_meta["night"] = np.floor(c6_meta["BJD"]).astype(np.int64)
    c6_meta = c6_meta[c6_meta["CPS"].isin(set(c2["CPS"]))].copy()

    pool_rows = []
    for r in c2.itertuples():
        sub_m = c6_meta[c6_meta["CPS"] == r.CPS]
        nights = np.sort(sub_m["night"].unique())
        if len(nights) < 50:
            continue
        mid = len(nights) // 2
        split_bjd = float(0.5 * (nights[mid - 1] + nights[mid]))
        n1 = int(np.sum(nights < split_bjd))
        n2 = int(np.sum(nights >= split_bjd))
        span1 = float(nights[n1 - 1] - nights[0])
        span2 = float(nights[-1] - nights[n1])
        pin, pinc, poutc, pout = rve.kopparapu_hz(float(r.Mass), float(r.Rad), float(r.Teff))
        if n1 < 25 or n2 < 25 or span1 < max(300.0, pin * 1.25):
            continue
        ep2_insts = sorted(sub_m[sub_m["BJD"] >= split_bjd]["Inst"].dropna().unique().tolist())
        pool_rows.append({
            "CPS": str(r.CPS), "SimbadName": str(r.SimbadName),
            "ra_deg": float(r.ra_deg), "dec_deg": float(r.dec_deg),
            "mass": float(r.Mass), "rad": float(r.Rad), "teff": float(r.Teff), "vmag": float(r.Vmag),
            "p_hz_in_opt": pin, "p_hz_in_cons": pinc, "p_hz_out_cons": poutc, "p_hz_out_opt": pout,
            "n_ep1_meta": n1, "n_ep2_meta": n2, "split_bjd": split_bjd,
            "span_ep1_d": span1, "span_ep2_d": span2,
            "ep2_has_apf": ("apf" in ep2_insts),
            "ep2_insts": ",".join(ep2_insts),
        })

    pool = pd.DataFrame(pool_rows).sort_values("n_ep1_meta", ascending=False).reset_index(drop=True)
    (LOCKS / "prongF_cls_northern_lock.json").write_text(json.dumps({
        "pool_name": "ProngF_Unsearched_CLS_Northern_MK_Dwarfs_Disjoint_Temporal_Epochs",
        "n_stars": int(len(pool)),
        "blind_rule": "Split midpoint computed from (CPS, Inst, BJD) timestamps only. ONLY Epoch 1 (BJD < split_bjd) loaded for discovery. Epoch 2 (BJD >= split_bjd, incl. independent APF) strictly unread until SHA-256 seal_prongF.json.",
        "stars": pool.to_dict(orient="records"),
    }, indent=2))
    print(f"Locked Prong F unsearched CLS M/K pool: {len(pool)} stars (APF in Ep2: {pool['ep2_has_apf'].sum()})", flush=True)

    # Load NEA + CLS published catalog (cls3/cls4/cls5) for known planet subtraction
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    # Read ONLY Epoch 1 rows from cls6.parquet (strictly filtering BJD < split_bjd per star!)
    split_map = dict(zip(pool["CPS"], pool["split_bjd"]))
    c6_all = pd.read_parquet(PRIOR_RV / "cls6.parquet")
    c6_all = c6_all[c6_all["CPS"].isin(split_map)].copy()
    c6_ep1 = c6_all[c6_all["BJD"] < c6_all["CPS"].map(split_map) - 0.05].copy()
    del c6_all  # Drop Epoch 2 immediately from memory!

    peaks = []
    for s in pool.itertuples():
        sub = c6_ep1[c6_ep1["CPS"] == s.CPS]
        d = prep_cls_ep1(sub, float(s.split_bjd))
        if len(d) < 22:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(200.0, s.p_hz_in_opt * 1.2):
            continue

        known_p = s03.get_known_periods(s.ra_deg, s.dec_deg, [s.SimbadName, s.CPS], nea, sc_nea, span)
        X0 = rve.build_X0(d, t_ref, known_p)
        if len(d) <= X0.shape[1] + 6:
            continue
        y = d["rv"].to_numpy()
        err = d["err"].to_numpy()
        ll0, sj0, b0, _ = rve.fit_profile_jitter_loglik(y, err, X0)

        p_lo = max(3.0, s.p_hz_in_opt * 0.90)
        p_hi = min(s.p_hz_out_opt * 1.10, 0.85 * span)
        if p_hi <= p_lo * 1.05:
            continue
        freqs = np.arange(1.0 / p_hi, 1.0 / p_lo, 1.0 / (8.0 * span))
        if len(freqs) > 12000:
            freqs = np.linspace(1.0 / p_hi, 1.0 / p_lo, 12000)

        res_w = rve.vectorized_gls(t_rel, y, err, X0, freqs, sj0)
        if res_w is None:
            continue

        # Fit GP RotationTerm if jitter > 1.8 m/s (catches planets buried under K/M-dwarf rotation!)
        gp0, res_gp = None, None
        if len(d) >= 30 and sj0 >= 1.8 and len(d) <= 220:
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
            f_fine = np.linspace(max(1e-4, fk - 1.5 / span), fk + 1.5 / span, 161)
            res_f = rve.vectorized_gls(t_rel, y, err, X0, f_fine, sj0)
            pk = float(1.0 / f_fine[int(np.argmax(res_f["dlnl_t"]))])
            w = 2.0 * np.pi / pk
            X1 = np.column_stack([X0, np.cos(w * t_rel), np.sin(w * t_rel)])
            ll1, sj1, b1, _ = rve.fit_profile_jitter_loglik(y, err, X1)
            dlnl_jit = float(ll1 - ll0)
            K_w = float(np.hypot(b1[-2], b1[-1]))

            dlnl_gp, K_gp = dlnl_jit, K_w
            if gp0 is not None:
                try:
                    gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"], 40.0), maxiter=50)
                    dlnl_gp = float(gp1["ll"] - gp0["ll"])
                    K_gp = float(np.hypot(gp1["beta"][-2], gp1["beta"][-1]))
                except Exception:
                    pass
            if max(dlnl_jit, dlnl_gp) < 7.5:
                continue

            sval_p = check_sval_ep1(d, t_ref, w)
            # LOO-3
            res0 = y - X0 @ b0
            keep = np.argsort(np.abs(res0))[:-3]
            l0_l, _, _, _ = rve.fit_profile_jitter_loglik(y[keep], err[keep], X0[keep])
            l1_l, _, _, _ = rve.fit_profile_jitter_loglik(y[keep], err[keep], X1[keep])
            dlnl_loo3 = float(l1_l - l0_l)

            # Half-split phase coherence
            mid = len(d) // 2
            cos_h = np.nan
            try:
                _, _, bh1, _ = rve.fit_profile_jitter_loglik(y[:mid], err[:mid], np.column_stack([np.ones(mid), np.cos(w * t_rel[:mid]), np.sin(w * t_rel[:mid])]))
                _, _, bh2, _ = rve.fit_profile_jitter_loglik(y[mid:], err[mid:], np.column_stack([np.ones(len(d)-mid), np.cos(w * t_rel[mid:]), np.sin(w * t_rel[mid:])]))
                v1, v2 = bh1[-2:], bh2[-2:]
                cos_h = float(np.dot(v1, v2) / max(np.linalg.norm(v1) * np.linalg.norm(v2), 1e-12))
            except Exception:
                pass

            k_eff = K_gp if src_mode == "gp_rot" else K_w
            msini = rve.rv_amp_to_mearth(k_eff, pk, s.mass)
            kflag = rve.is_known_or_alias(pk, span, known_p)
            aflag = rve.check_common_alias(pk)
            in_opt = (s.p_hz_in_opt <= pk <= s.p_hz_out_opt)
            in_cons = (s.p_hz_in_cons <= pk <= s.p_hz_out_cons)

            rec = {
                "CPS": s.CPS, "SimbadName": s.SimbadName, "ra_deg": s.ra_deg, "dec_deg": s.dec_deg,
                "mass": s.mass, "teff": s.teff, "vmag": s.vmag,
                "n_ep1": len(d), "n_ep2_meta": s.n_ep2_meta, "split_bjd": s.split_bjd,
                "ep2_has_apf": s.ep2_has_apf, "span_ep1_d": span,
                "src_mode": src_mode, "P_cand": pk, "in_opt_hz": in_opt, "in_cons_hz": in_cons,
                "msini_me": msini, "known_flag": kflag, "alias_flag": aflag,
                "known_p": json.dumps(known_p), "gp_per": gp0["period_gp"] if gp0 else np.nan,
                "K_ms": K_w, "K_gp_ms": K_gp, "dlnl_jit": dlnl_jit, "dlnl_gp": dlnl_gp,
                "dlnl_loo3": dlnl_loo3, "sval_p": sval_p, "half_cos_dphi": cos_h, "sj0": sj0,
            }
            peaks.append(rec)
            if in_opt and kflag == "" and aflag == "" and msini <= 10.5 and max(dlnl_jit, dlnl_gp) >= 8.0 and sval_p >= 0.01:
                print(
                    f"  [CLS-{src_mode:6s}] {s.SimbadName:12s} (n1={len(d):3d} n2={s.n_ep2_meta:3d} APF={int(s.ep2_has_apf)}) | P={pk:7.2f}d ({'CONS' if in_cons else 'OPT '}) M={msini:4.2f}Me K={k_eff:4.2f} "
                    f"| dlnL_w={dlnl_jit:5.1f} GP={dlnl_gp:5.1f} loo3={dlnl_loo3:5.1f} | sval_p={sval_p:.4f} cos={cos_h:+.2f}",
                    flush=True,
                )

    df_out = pd.DataFrame(peaks)
    if len(df_out):
        df_out["score"] = np.nanmax(np.column_stack([df_out["dlnl_jit"].fillna(0), df_out["dlnl_gp"].fillna(0)]), axis=1)
        df_out = df_out.sort_values("score", ascending=False).reset_index(drop=True)
    df_out.to_csv(REPORTS / "prongF_cls_ep1_peaks.csv", index=False)
    print(f"\nProng F CLS northern Epoch-1 discovery finished in {time.time()-t0:.1f}s -> {len(df_out)} peaks across {len(pool)} stars!", flush=True)


if __name__ == "__main__":
    main()
