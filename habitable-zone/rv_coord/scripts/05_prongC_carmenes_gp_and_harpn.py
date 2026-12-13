#!/usr/bin/env python3
"""Prong C: Independent Northern Precision RV Extension & GP-Enhanced CARMENES Search!
Two sub-prongs:
  C1) GP-enhanced (celerite2 RotationTerm) re-search of ALL eligible CARMENES DR1 M dwarfs
      that have STRICTLY UNRETRIEVED disjoint holdouts in Tal-Or+2019 HIRES (1,672 stars),
      unretrieved CLS, or unretrieved ESO Phase 3 HARPS/ESPRESSO (2017-2026), PLUS
      the untested northern CARMENES candidate G 192-13 (J06011+595, 36.51d, 2.93 Me -> Tal-Or+19 HIRES).
  C2) DACE public HARPN (La Palma, northern hemisphere; 5,425 spectra) Disjoint Temporal-Epoch
      Discovery Search on K/M/late-G dwarfs (mass <= 0.95 Msun, >=36 nights, >=400d span),
      fetching ONLY Epoch 1 via server-side DACE `filters={"rjd": {"max": split_mjd - 0.1}}`!
      Epoch 2 RVs NEVER leave DACE until AFTER SHA-256 cryptographic seal."""
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.stats import f as f_dist

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve
s03 = __import__("03_prongA_harps_discovery")

# Reuse CARMENES cleaner from rv_neon (read-only import)
RV_NEON = Path(__file__).resolve().parent.parent.parent / "rv_neon"
sys.path.insert(0, str(RV_NEON / "scripts"))
from importlib import import_module
neon02 = import_module("02_carmenes_search")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
LOCKS = ROOT / "locks"
HARPN_EP1 = DATA / "prongC_harpn_ep1_only"
HARPN_EP1.mkdir(parents=True, exist_ok=True)
PRIOR = Path(__import__('os').environ['PREV'])
DACE_RC = PRIOR / "ref/anonymous"


def run_c1_carmenes_gp():
    print("=== PRONG C1: GP-ENHANCED CARMENES DR1 DISCOVERY (WITH UNRETRIEVED HOLDOUTS) ===", flush=True)
    cat = pd.read_parquet(RV_NEON / "data/carmenes_catalog_hz.parquet")
    rvs = pd.read_parquet(RV_NEON / "data/carmenes_rvs.parquet")
    with open(RV_NEON / "data/strict_known_planets.json") as f:
        known_map = json.load(f)

    # Metadata-only cross-match of ALL 361 CARMENES stars against Tal-Or+19 HIRES, CLS, ESO P3 HARPS/ESPRESSO!
    th = pd.read_parquet(DATA / "talor19_hires_stars_meta.parquet")
    cls2 = pd.read_parquet(PRIOR / "data/rv/cls2.parquet")
    cls6_n = pd.read_parquet(PRIOR / "data/rv/cls6.parquet", columns=["CPS", "BJD"]).groupby("CPS")["BJD"].apply(lambda s: int(np.floor(s).nunique())).to_dict()
    eso_esp = pd.read_parquet(DATA / "eso_p3_espresso_enriched.parquet")
    eso_hp = pd.read_parquet(DATA / "eso_p3_harps_post2017_enriched.parquet")

    # Audit what rv_neon already accessed (NEVER count already-accessed holdouts as blind!)
    neon_dace_cids = {p.stem for p in (RV_NEON / "data/holdout_dace").glob("*.parquet")}
    neon_cls_cids = set(pd.read_csv(RV_NEON / "reports/blind_holdout_cls_results.csv")["carmenes_id"])

    sc_c = SkyCoord(cat["ra"].fillna(0).to_numpy() * u.deg, cat["dec"].fillna(0).to_numpy() * u.deg)
    idx_th, sep_th, _ = sc_c.match_to_catalog_sky(SkyCoord(th["ra"].to_numpy() * u.deg, th["dec"].to_numpy() * u.deg))
    idx_cls, sep_cls, _ = sc_c.match_to_catalog_sky(SkyCoord(cls2["_RA"].to_numpy() * u.deg, cls2["_DE"].to_numpy() * u.deg))
    idx_ee, sep_ee, _ = sc_c.match_to_catalog_sky(SkyCoord(eso_esp["ra_deg"].to_numpy() * u.deg, eso_esp["dec_deg"].to_numpy() * u.deg))
    idx_eh, sep_eh, _ = sc_c.match_to_catalog_sky(SkyCoord(eso_hp["ra_deg"].to_numpy() * u.deg, eso_hp["dec_deg"].to_numpy() * u.deg))

    cat = cat.copy()
    cat["talor_name"] = [str(th.iloc[j]["Name"]).strip() if s < 45.0 else "" for j, s in zip(idx_th, sep_th.arcsec)]
    cat["talor_nobs"] = [int(th.iloc[j]["Nobs"]) if (s < 45.0 and pd.notna(th.iloc[j]["Nobs"])) else 0 for j, s in zip(idx_th, sep_th.arcsec)]
    cat["cls_cps"] = [str(cls2.iloc[j]["CPS"]) if s < 45.0 else "" for j, s in zip(idx_cls, sep_cls.arcsec)]
    cat["cls_n"] = [int(cls6_n.get(str(cls2.iloc[j]["CPS"]), 0)) if s < 45.0 else 0 for j, s in zip(idx_cls, sep_cls.arcsec)]
    cat["eso_esp_n"] = [int(eso_esp.iloc[j]["n_nights"]) if s < 60.0 else 0 for j, s in zip(idx_ee, sep_ee.arcsec)]
    cat["eso_hp17_n"] = [int(eso_hp.iloc[j]["n_nights"]) if s < 60.0 else 0 for j, s in zip(idx_eh, sep_eh.arcsec)]
    cat["neon_dace_used"] = cat["carmenes_id"].isin(neon_dace_cids)
    cat["neon_cls_used"] = cat["carmenes_id"].isin(neon_cls_cids)

    # Eligible stars: >=30 CARMENES RVs, not SB2/ST3, not in prior 557, AND has at least one STRICTLY UNRETRIEVED holdout (>=15 obs)!
    has_blind_holdout = (
        (cat["talor_nobs"] >= 15)
        | ((cat["cls_n"] >= 15) & (~cat["neon_cls_used"]))
        | ((cat["eso_esp_n"] >= 12) & (~cat["neon_dace_used"]))
        | ((cat["eso_hp17_n"] >= 15) & (~cat["neon_dace_used"]))
    )
    elig = cat[
        (cat["n_rv"] >= 30) & (cat["prior_tic"] <= 0) & (~cat["remarks"].fillna("").str.contains("SB2|ST3", regex=True))
        & cat["p_hz_in_opt"].notna() & has_blind_holdout
    ].copy().reset_index(drop=True)
    print(f"Eligible CARMENES stars with strictly unretrieved holdouts (Tal-Or19/CLS/ESO): {len(elig)}", flush=True)

    peaks = []
    for s in elig.itertuples():
        d = neon02.clean_and_bin_star(rvs[rvs["object"] == s.carmenes_id])
        if len(d) < 30:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(30.0, s.p_hz_in_opt * 1.4):
            continue
        # Prepare uniform columns for rv_engine
        d["rv"] = d["a_rv"]
        d["err"] = d["err_a_rv"]
        d["group"] = "CARM"

        plist = known_map.get(s.carmenes_id, [])
        known_p = sorted(set(float(p["period"]) for p in plist if p["period"] is not None and float(p["period"]) < 1.8 * span))
        if s.carmenes_id == "J02530+168":
            known_p = [4.90634, 11.416, 26.13]
        elif "Barnard" in str(s.name):
            known_p = [2.3402, 3.1533, 4.1244, 6.7392]

        X0 = rve.build_X0(d, t_ref, known_p)
        if len(d) <= X0.shape[1] + 6:
            continue
        y = d["rv"].to_numpy()
        err = d["err"].to_numpy()
        ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)

        # Fit celerite2 RotationTerm GP on ALL stars with sj0 >= 2.0 m/s!
        if sj0 < 2.0:
            continue
        p_hints = (float(s.p_rot), float(s.p_rot) / 2.0) if (pd.notna(s.p_rot) and float(s.p_rot) > 2.5) else (15.0, 40.0, 90.0)
        try:
            gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=p_hints, maxiter=60)
        except Exception:
            continue
        if gp0["ll"] < ll0 + 2.5:
            continue  # GP didn't beat white noise; white noise already searched in rv_neon!

        p_lo = max(2.0, s.p_hz_in_opt * 0.90)
        p_hi = min(s.p_hz_out_opt * 1.10, 0.85 * span)
        if p_hi <= p_lo * 1.05:
            continue
        freqs = np.arange(1.0 / p_hi, 1.0 / p_lo, 1.0 / (10.0 * span))
        res_gp = rve.gp_whitened_periodogram(t_rel, y, err, X0, freqs, gp0["params"])

        # Top 2 GP-discovered peaks!
        picked = []
        for ii in np.argsort(res_gp["dlnl_gp"])[::-1]:
            fk = float(freqs[ii])
            if any(abs(fk - fp) < 1.8 / span for fp in picked):
                continue
            if res_gp["dlnl_gp"][ii] < 7.5:
                break
            picked.append(fk)
            pk = 1.0 / fk
            # Re-optimize full GP jointly with planet!
            om = 2.0 * np.pi * fk
            X1 = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
            gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"],), maxiter=60)
            dlnl_gp_exact = float(gp1["ll"] - gp0["ll"])
            K_gp = float(math.hypot(gp1["beta"][-2], gp1["beta"][-1]))
            ll1_w, sj1_w, b1_w, _ = rve.fit_profile_jitter_loglik(y, err, X1)
            dlnl_w = float(ll1_w - ll0)
            msini = rve.rv_amp_to_mearth(K_gp, pk, s.mass)
            kflag = rve.is_known_or_alias(pk, span, known_p)
            aflag = rve.check_common_alias(pk)
            in_opt = (s.p_hz_in_opt <= pk <= s.p_hz_out_opt)
            in_cons = (s.p_hz_in_cons <= pk <= s.p_hz_out_cons)
            # Check activity indicator p-value across CARMENES indicators
            f_loc = np.linspace(max(1e-4, fk - 1.5 / span), fk + 1.5 / span, 21)
            ind_p = {}
            for c in ["dlw", "ccf_fwhm", "ccf_bis", "ccf_contrast", "halpha", "cai", "berv"]:
                if c not in d.columns:
                    continue
                sub = d.dropna(subset=[c])
                if len(sub) < 15 or sub[c].std() <= 0:
                    continue
                ts_a = sub["bjd"].to_numpy() - t_ref
                vs_a = sub[c].to_numpy()
                X0a = np.column_stack([np.ones_like(ts_a), ts_a / span])
                ra = rve.vectorized_gls(ts_a, vs_a, np.ones_like(vs_a) * np.std(vs_a), X0a, f_loc, 0.0)
                if ra is not None:
                    ind_p[c] = float(f_dist.sf(float(np.max(ra["f_stat"])), 2, ra["nu1"]))
            mc = min(ind_p, key=ind_p.get) if ind_p else ""
            mp = ind_p[mc] if mc else 1.0

            rec = {
                "carmenes_id": s.carmenes_id, "star": s.name, "ra": s.ra, "dec": s.dec,
                "mass": s.mass, "n_nights": len(d), "span_d": span, "p_rot_cat": s.p_rot,
                "P_cand": pk, "in_opt_hz": in_opt, "in_cons_hz": in_cons,
                "msini_me": msini, "K_gp_ms": K_gp, "dlnl_gp_exact": dlnl_gp_exact,
                "dlnl_white": dlnl_w, "gp_per": gp0["period_gp"], "gp_dlnl_null": gp0["ll"] - ll0,
                "min_act_col": mc, "min_act_p": mp, "known_flag": kflag, "alias_flag": aflag,
                "talor_nobs": s.talor_nobs, "talor_name": s.talor_name,
                "cls_n": s.cls_n, "cls_cps": s.cls_cps, "neon_cls_used": s.neon_cls_used,
                "eso_esp_n": s.eso_esp_n, "eso_hp17_n": s.eso_hp17_n, "neon_dace_used": s.neon_dace_used,
            }
            peaks.append(rec)
            if in_opt and kflag == "" and aflag == "" and msini <= 10.0 and dlnl_gp_exact >= 7.0:
                print(
                    f"  [CARM-GP] {s.carmenes_id:11s} {s.name:15s} n={len(d):3d} | P={pk:6.2f}d ({'CONS' if in_cons else 'OPT '}) M={msini:4.2f}Me K_gp={K_gp:4.2f} "
                    f"| dlnL_GP={dlnl_gp_exact:5.1f} (w={dlnl_w:5.1f}, GP_P={gp0['period_gp']:5.1f}d) | act_p={mp:.4f}({mc}) "
                    f"| Hold: TalOr={s.talor_nobs} CLS={s.cls_n}(u={int(s.neon_cls_used)}) ESP={s.eso_esp_n} H17={s.eso_hp17_n}(u={int(s.neon_dace_used)})",
                    flush=True,
                )
            if len(picked) >= 2:
                break

    df_c1 = pd.DataFrame(peaks).sort_values("dlnl_gp_exact", ascending=False) if peaks else pd.DataFrame()
    df_c1.to_csv(REPORTS / "prongC1_carmenes_gp_peaks.csv", index=False)
    print(f"Prong C1 done -> {len(df_c1)} GP peaks saved.", flush=True)


def run_c2_dace_harpn():
    print("\n=== PRONG C2: DACE PUBLIC HARPN (NORTHERN) TEMPORAL-EPOCH DISCOVERY ===", flush=True)
    hn_inv = pd.read_csv(REPORTS / "dace_harpn_inventory.csv")
    hn_meta = pd.read_parquet(DATA / "dace_harpn_meta.parquet").dropna(subset=["obs_start_mjd"]).copy()
    hn_meta["night"] = np.floor(hn_meta["obs_start_mjd"] + 0.5).astype(np.int64)
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    # Enrich HARPN inventory with NEA stellar parameters (all 40 HARPN targets >=15n have NEA hosts!)
    pool_rows = []
    for r in hn_inv.itertuples():
        if r.n_harpn_nights < 36 or r.span_d < 400.0 or r.in_prior_557:
            continue
        sc = SkyCoord(r.ra_deg * u.deg, r.dec_deg * u.deg)
        hits = np.where(sc.separation(sc_nea).arcsec < 60.0)[0]
        if len(hits) == 0:
            continue
        sub_nea = nea.iloc[hits]
        mass = float(sub_nea["st_mass"].median()) if sub_nea["st_mass"].notna().any() else np.nan
        rad = float(sub_nea["st_rad"].median()) if sub_nea["st_rad"].notna().any() else np.nan
        teff = float(sub_nea["st_teff"].median()) if sub_nea["st_teff"].notna().any() else np.nan
        if not (np.isfinite(mass) and np.isfinite(rad) and np.isfinite(teff) and mass <= 0.95):
            continue
        pin, pinc, poutc, pout = rve.kopparapu_hz(mass, rad, teff)
        # Compute exact metadata-only midpoint split_mjd
        sub_m = hn_meta[(hn_meta["target_name"].fillna("").str.strip() == r.key) | (hn_meta["target_catname"].fillna("").str.strip() == r.target_catname)]
        nights = np.sort(sub_m["night"].unique())
        if len(nights) < 36:
            continue
        mid = len(nights) // 2
        split_mjd = float(0.5 * (nights[mid - 1] + nights[mid]))
        n1 = int(np.sum(nights < split_mjd))
        n2 = int(np.sum(nights >= split_mjd))
        span1 = float(nights[n1 - 1] - nights[0])
        if n1 < 18 or n2 < 18 or span1 < max(60.0, pin * 1.1):
            continue
        pool_rows.append({
            "key": r.key, "target_catname": r.target_catname, "ra_deg": r.ra_deg, "dec_deg": r.dec_deg,
            "sp_type": r.sp_type, "mass": mass, "rad": rad, "teff": teff,
            "p_hz_in_opt": pin, "p_hz_in_cons": pinc, "p_hz_out_cons": poutc, "p_hz_out_opt": pout,
            "n_ep1_meta": n1, "n_ep2_meta": n2, "split_mjd": split_mjd, "span_ep1_d": span1,
            "n_cls_nights": int(r.n_cls_nights),
        })
    pool = pd.DataFrame(pool_rows)
    (LOCKS / "prongC2_harpn_temporal_lock.json").write_text(json.dumps({
        "pool_name": "ProngC2_DACE_HARPN_Disjoint_Temporal_Epochs",
        "n_stars": len(pool),
        "stars": pool.to_dict(orient="records"),
    }, indent=2))
    print(f"Locked Prong C2 DACE HARPN pool (mass<=0.95, >=36n): {len(pool)} stars", flush=True)
    if len(pool) == 0:
        return
    print(pool[["key", "sp_type", "mass", "teff", "p_hz_in_opt", "p_hz_out_opt", "n_ep1_meta", "n_ep2_meta", "split_mjd", "n_cls_nights"]].to_string(index=False), flush=True)

    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    peaks = []
    for s in pool.itertuples():
        safe = "".join(c if c.isalnum() else "_" for c in s.key).strip("_")
        cpath = HARPN_EP1 / f"{safe}_harpn_ep1.parquet"
        if cpath.exists():
            raw = pd.read_parquet(cpath)
        else:
            try:
                raw = dace.get_timeseries(
                    target=s.key,
                    filters={"rjd": {"max": float(s.split_mjd) - 0.1}},
                    rv_sources=None,
                    sorted_by_instrument=False,
                    output_format="pandas",
                )
                if isinstance(raw, pd.DataFrame) and len(raw):
                    assert float(raw["rjd"].max()) < float(s.split_mjd), f"LEAKAGE on {s.key}!"
                    raw.to_parquet(cpath, index=False)
                else:
                    raw = pd.DataFrame()
            except Exception as e:
                print(f"  [ERR HARPN EP1] {s.key}: {e}", flush=True)
                continue
            time.sleep(0.25)
        d = rve.clean_and_bin_dace(raw, s.ra_deg, s.dec_deg, inst_allow=["HARPN"], rjd_max=float(s.split_mjd) - 0.05)
        if len(d) < 18:
            continue
        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(30.0, s.p_hz_in_opt * 1.1):
            continue
        known_p = s03.get_known_periods(s.ra_deg, s.dec_deg, [s.key, s.target_catname], nea, sc_nea, span)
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
        gp0 = None
        if len(d) >= 24 and sj0 >= 1.5:
            try:
                gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(15.0, 40.0, 90.0), maxiter=60)
                if gp0["ll"] <= ll0 + 2.5:
                    gp0 = None
            except Exception:
                gp0 = None
        picked = []
        for ii in np.argsort(res_w["dlnl_t"])[::-1]:
            fk = float(freqs[ii])
            if any(abs(fk - fp) < 1.8 / span for fp in picked):
                continue
            if res_w["dlnl_t"][ii] < 6.5:
                break
            picked.append(fk)
            pk = 1.0 / fk
            vet = s03.vet_discovery_peak(d, t_ref, known_p, fk, ll0, sj0, gp0=gp0)
            msini = rve.rv_amp_to_mearth(vet["K_ms"], pk, s.mass)
            kflag = rve.is_known_or_alias(pk, span, known_p)
            aflag = rve.check_common_alias(pk)
            in_opt = (s.p_hz_in_opt <= pk <= s.p_hz_out_opt)
            in_cons = (s.p_hz_in_cons <= pk <= s.p_hz_out_cons)
            peaks.append({
                "key": s.key, "ra_deg": s.ra_deg, "dec_deg": s.dec_deg, "mass": s.mass,
                "n_ep1": len(d), "n_ep2_meta": s.n_ep2_meta, "split_mjd": s.split_mjd,
                "P_cand": pk, "in_opt_hz": in_opt, "in_cons_hz": in_cons,
                "msini_me": msini, "known_flag": kflag, "alias_flag": aflag,
                "known_p": json.dumps(known_p), **vet,
            })
            if in_opt and kflag == "" and aflag == "" and msini <= 10.0 and vet["dlnl_jit"] >= 6.8:
                print(
                    f"  [HARPN] {s.key:14s} n1={len(d):2d} n2={s.n_ep2_meta:2d} | P={pk:7.2f}d ({'CONS' if in_cons else 'OPT '}) M={msini:4.2f}Me K={vet['K_ms']:4.2f} "
                    f"| dlnL_w={vet['dlnl_jit']:5.1f} det={vet['dlnl_detrend']:5.1f} GP={vet['dlnl_gp']:5.1f} loo3={vet['dlnl_loo3']:5.1f} | ccf_p={vet['min_ccf_p']:.4f} cos={vet['half_cos_dphi']:+.2f}",
                    flush=True,
                )
            if len(picked) >= 3:
                break
    df_c2 = pd.DataFrame(peaks).sort_values("dlnl_jit", ascending=False) if peaks else pd.DataFrame()
    df_c2.to_csv(REPORTS / "prongC2_harpn_ep1_peaks.csv", index=False)
    print(f"Prong C2 done -> {len(df_c2)} HARPN Epoch-1 peaks saved.", flush=True)


if __name__ == "__main__":
    run_c1_carmenes_gp()
    run_c2_dace_harpn()
