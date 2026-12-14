#!/usr/bin/env python3
"""Step 4: Verify SHA-256 cryptographic seal on frozen_predictions_prong1_lp462_spirou.json,
log explicit post-seal retrieval UTC timestamps, stream CADC APERO 0.7.295 v.fits HDU0+HDU1
headers via HTTP Range (max 2 workers, 0 FITS stored), deduplicate exposures, bin nightly,
and execute blind confirmation tests + GP + sign-flip/quadrature/window-alias/activity vetting."""
import concurrent.futures
import hashlib
import io
import json
import re
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA = ROOT / "data" / "prong1_spirou_headers"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
LOGS = ROOT / "logs"
DATA.mkdir(parents=True, exist_ok=True)
REPORTS.mkdir(parents=True, exist_ok=True)
LOGS.mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
import rv_engine as rve

CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
CADC_RAVEN = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/"


def verify_seal() -> tuple[dict, str]:
    p_path = PRED / "frozen_predictions_prong1_lp462_spirou.json"
    s_path = PRED / "seal_prong1_lp462_spirou.json"
    raw = p_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    now_utc = datetime.now(timezone.utc).isoformat()
    assert now_utc > seal["frozen_utc"], f"Clock anomaly: now {now_utc} <= frozen {seal['frozen_utc']}"
    print(f"SEAL PRONG 1 VERIFIED OK: {sha}", flush=True)
    print(f"  Frozen UTC:    {seal['frozen_utc']}", flush=True)
    print(f"  Post-seal UTC: {now_utc}", flush=True)
    return json.loads(raw.decode("utf-8")), seal["frozen_utc"]


def parse_vfits_header_range(uri: str, session: requests.Session) -> dict:
    url = CADC_RAVEN + uri
    for byte_max in (172799, 287999):
        for attempt in range(2):
            try:
                r = session.get(url, headers={"Range": f"bytes=0-{byte_max}"}, timeout=25)
                if r.status_code not in (200, 206):
                    if attempt == 0 and r.status_code >= 500:
                        time.sleep(0.5)
                        continue
                    return {"uri": uri, "ok": False, "err": f"http_{r.status_code}"}
                buf = r.content
                def read_hdr(data, off):
                    pos = off
                    cb = bytearray()
                    while pos + 2880 <= len(data):
                        blk = data[pos:pos + 2880]
                        cb.extend(blk)
                        pos += 2880
                        for j in range(0, 2880, 80):
                            if blk[j:j + 8] == b"END     ":
                                return fits.Header.fromstring(cb.decode("ascii", errors="ignore")), pos
                    return None, pos
                h0, off1 = read_hdr(buf, 0)
                if h0 is None:
                    break
                h1, off2 = read_hdr(buf, off1)
                if h1 is None:
                    break
                def g(hdr, key):
                    v = hdr.get(key, np.nan)
                    try:
                        return float(v)
                    except Exception:
                        return np.nan
                return {
                    "uri": uri, "ok": True,
                    "version": str(h1.get("VERSION", h0.get("VERSION", ""))),
                    "drspdate": str(h0.get("DRSPDATE", "")),
                    "drsobjn": str(h1.get("DRSOBJN", h0.get("OBJECT", ""))).strip(),
                    "bjd": g(h1, "BJD"),
                    "mjdmid": g(h1, "MJDMID"),
                    "exptime": g(h1, "EXPTIME"),
                    "berv": g(h1, "BERV"),
                    "airmass": g(h1, "AIRMASS"),
                    "spemsnr": g(h1, "SPEMSNR"),
                    "ccfsnrst": g(h1, "CCFSNRST"),
                    "rv_obj_kms": g(h1, "RV_OBJ"),
                    "rv_corr_kms": g(h1, "RV_CORR"),
                    "rv_drift_kms": g(h1, "RV_DRIFT"),
                    "wfpdrift_kms": g(h1, "WFPDRIFT"),
                    "mkt_arv_ms": g(h1, "MKT_ARV"),
                    "mkt_aerv_ms": g(h1, "MKT_AERV"),
                    "ccf_fwhm": g(h1, "CCFMFWHM"),
                    "ccf_cont": g(h1, "CCFMCONT"),
                    "ccf_bis": g(h1, "CCFMBISV"),
                    "tlpeh2o": g(h1, "TLPEH2O"),
                }
            except Exception as e:
                if attempt == 0:
                    time.sleep(0.5)
                    continue
                return {"uri": uri, "ok": False, "err": str(e)[:80]}
    return {"uri": uri, "ok": False, "err": "incomplete_header"}


def norm_obj(s: str) -> str:
    return re.sub(r"[\s_]+", "", str(s).upper()).replace("+", "P").replace("-", "M").replace("GL", "GJ")


def fetch_spirou_target_headers(sp_target: str, max_per_night: int, retrieval_log: list) -> pd.DataFrame:
    safe = re.sub(r"[^A-Za-z0-9]+", "_", sp_target).strip("_")
    cpath = DATA / f"{safe}_vfits_headers.csv"
    if cpath.exists():
        return pd.read_csv(cpath)

    t_start_utc = datetime.now(timezone.utc).isoformat()
    q = (
        "SELECT o.obsID, o.target_name, p.productID, p.time_bounds_lower, p.dataRelease, a.uri "
        "FROM caom2.Observation AS o "
        "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        "JOIN caom2.Artifact AS a ON p.planeID = a.planeID "
        f"WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
        f"AND o.target_name = '{sp_target}' "
        "AND p.productID LIKE '%v' AND a.uri LIKE '%v.fits' AND p.dataRelease <= '2026-12-13' "
        "ORDER BY p.time_bounds_lower ASC"
    )
    r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=45)
    r.raise_for_status()
    meta = pd.read_csv(io.BytesIO(r.content)).drop_duplicates(subset=["uri"]).reset_index(drop=True)
    meta["night"] = np.floor(meta["time_bounds_lower"]).astype(int)
    if max_per_night > 0:
        # Take up to max_per_night unique exposures per night (no double counting)
        sub_meta = meta.groupby("night", group_keys=False).head(max_per_night).reset_index(drop=True)
    else:
        sub_meta = meta
    uris = sub_meta["uri"].tolist()
    print(f"  Streaming {sp_target}: {len(uris)}/{len(meta)} unique v.fits headers across {meta['night'].nunique()} nights (post-seal {t_start_utc})...", flush=True)

    t0 = time.time()
    sess = requests.Session()
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(parse_vfits_header_range, u, sess) for u in uris]
        for f in concurrent.futures.as_completed(futs):
            rows.append(f.result())
    df = pd.DataFrame(rows)
    n_ok = int(df["ok"].sum())
    n_fail = int((~df["ok"]).sum())
    fail_errs = df.loc[~df["ok"], "err"].value_counts().to_dict() if n_fail else {}
    t_end_utc = datetime.now(timezone.utc).isoformat()
    print(f"    -> Done {sp_target}: {n_ok}/{len(uris)} ok ({n_fail} fail) in {time.time()-t0:.1f}s | versions={df.loc[df['ok'],'version'].value_counts().to_dict()}", flush=True)
    retrieval_log.append({
        "spirou_target": sp_target,
        "post_seal_start_utc": t_start_utc,
        "post_seal_end_utc": t_end_utc,
        "total_public_vfits": int(len(meta)),
        "total_nights": int(meta["night"].nunique()),
        "requested_uris": int(len(uris)),
        "ok_headers": n_ok,
        "failed_headers": n_fail,
        "fail_errors": fail_errs,
    })
    ok = df[df["ok"]].drop_duplicates(subset=["uri"]).sort_values("bjd").reset_index(drop=True)
    ok.to_csv(cpath, index=False)
    return ok


def build_nightly_rv(raw: pd.DataFrame, expected_target: str, use_drift: bool = True) -> pd.DataFrame:
    """Strictly filter VERSION == 0.7.295, matching DRSOBJN, finite MKT_ARV, 5-MAD clip, and nightly IVW bin."""
    d = raw.copy()
    d = d[d["version"].astype(str) == "0.7.295"].copy()
    exp_norm = norm_obj(expected_target)
    d = d[d["drsobjn"].apply(norm_obj) == exp_norm].copy()
    d = d.dropna(subset=["bjd", "mkt_arv_ms"]).copy()
    if use_drift:
        d["rv_exp"] = d["mkt_arv_ms"].to_numpy() + d["rv_drift_kms"].fillna(0.0).to_numpy() * 1000.0
    else:
        d["rv_exp"] = d["mkt_arv_ms"].to_numpy()
    d["err_exp"] = d["mkt_aerv_ms"].fillna(3.0).clip(lower=1.0, upper=25.0)
    # 5-MAD clip on exposures
    med = float(np.median(d["rv_exp"]))
    mad = 1.4826 * float(np.median(np.abs(d["rv_exp"] - med)))
    d = d[np.abs(d["rv_exp"] - med) <= max(5.0 * mad, 40.0)].copy()

    # Nightly IVW bin (no double counting: unique exposures already enforced by URI)
    d["night"] = np.floor(d["bjd"] - 2400000.0).astype(np.int64)
    rows = []
    for ng, g in d.groupby("night", sort=True):
        w = 1.0 / np.maximum(g["err_exp"].to_numpy(), 1.0) ** 2
        ws = float(np.sum(w))
        rec = {
            "bjd": float(np.sum(w * g["bjd"].to_numpy()) / ws),
            "rv": float(np.sum(w * g["rv_exp"].to_numpy()) / ws),
            "err": float(1.0 / np.sqrt(ws)),
            "n_exp": int(len(g)),
            "group": "SPIROU_07295",
        }
        for c in ("berv", "ccf_fwhm", "ccf_bis", "ccf_cont", "tlpeh2o", "airmass", "rv_drift_kms", "spemsnr"):
            rec[c] = float(np.nanmean(g[c].to_numpy())) if c in g.columns and g[c].notna().any() else np.nan
        rows.append(rec)
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    # Second 5-MAD clip on nightly means
    med2 = float(np.median(out["rv"]))
    mad2 = 1.4826 * float(np.median(np.abs(out["rv"] - med2)))
    out = out[np.abs(out["rv"] - med2) <= max(5.0 * mad2, 35.0)].reset_index(drop=True)
    out["rv"] = out["rv"] - float(out["rv"].median())
    return out


def vet_spirou_telemetry(d: pd.DataFrame, pred: dict) -> tuple[str, float, dict]:
    t_ref = float(pred["t_ref_bjd"])
    om = 2.0 * np.pi * float(pred["freq_pred_dinv"])
    mc, mp = "", 1.0
    pvals = {}
    for col in ("ccf_fwhm", "ccf_bis", "ccf_cont", "berv", "tlpeh2o", "airmass", "rv_drift_kms"):
        if col not in d.columns or d[col].notna().sum() < 15:
            continue
        sub = d.dropna(subset=[col])
        if sub[col].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - t_ref
        vs = sub[col].to_numpy()
        X0 = np.column_stack([np.ones_like(ts), ts / 365.25])
        X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
        b0, _, _, _ = np.linalg.lstsq(X0, vs, rcond=None)
        b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
        rss0 = float(np.sum((vs - X0 @ b0)**2))
        rss1 = float(np.sum((vs - X1 @ b1)**2))
        df2 = len(sub) - 4
        if df2 >= 5 and rss1 > 0:
            F = ((rss0 - rss1) / 2.0) / (rss1 / df2)
            pv = float(stats.f.sf(F, 2, df2))
            pvals[col] = round(pv, 5)
            if pv < mp:
                mp, mc = pv, col
    return mc, mp, pvals


def eval_gp_fixed_phase(d: pd.DataFrame, pred: dict) -> dict:
    """Exact celerite2 RotationTerm GP fixed-phase evaluation + amplitude & se_K."""
    t_ref = float(pred["t_ref_bjd"])
    t_rel = d["bjd"].to_numpy() - t_ref
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    kp = pred.get("known_periods_subtracted", []) or []
    X0 = rve.build_X0(d, t_ref, kp)
    gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(30.0, 75.0, 180.0), maxiter=80)
    om = 2.0 * np.pi * float(pred["freq_pred_dinv"])
    A, B, Kp = float(pred["A_pred"]), float(pred["B_pred"]), float(pred["K_pred_ms"])
    u = (A * np.cos(om * t_rel) + B * np.sin(om * t_rel)) / Kp
    X1 = np.column_stack([X0, u])
    gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"], 70.0), maxiter=80)
    dlnl_gp = float(gp1["ll"] - gp0["ll"])
    k_gp = float(gp1["beta"][-1])
    z_gp = float(np.sign(k_gp) * np.sqrt(max(2.0 * dlnl_gp, 0.0)))
    # Also compute exact GP Hessian se_K at fixed gp0 kernel (whitened GLS)
    try:
        order = np.argsort(t_rel)
        ts = np.asarray(t_rel[order], dtype=float)
        for i in range(1, len(ts)):
            if ts[i] <= ts[i - 1]:
                ts[i] = ts[i - 1] + 1e-6
        ys = np.asarray(y[order], dtype=float)
        err2s = np.asarray(err[order], dtype=float) ** 2
        Xs = np.asarray(X1[order], dtype=float)
        _, beta_fix, gp_fix = rve._gp_profile_ll(gp0["params"], ts, ys, err2s, Xs)
        KiX = gp_fix.apply_inverse(Xs)
        cov_gp = np.linalg.pinv(Xs.T @ KiX)
        se_k_gp = float(np.sqrt(max(cov_gp[-1, -1], 1e-9)))
        k_gp_fix = float(beta_fix[-1])
        z_gp_fix = k_gp_fix / se_k_gp
    except Exception:
        se_k_gp, k_gp_fix, z_gp_fix = np.nan, k_gp, z_gp
    return {
        "gp_prot_d": round(float(gp0["period_gp"]), 2),
        "gp_sj_ms": round(float(gp0["sigma_jit"]), 3),
        "K_gp_ms": round(k_gp, 3),
        "K_gp_fix_ms": round(k_gp_fix, 3),
        "se_K_gp_ms": round(se_k_gp, 3),
        "z_gp_fix": round(z_gp_fix, 3),
        "z_gp_ll": round(z_gp, 3),
        "dlnl_gp_fixed": round(dlnl_gp, 3),
    }


def main():
    payload, frozen_utc = verify_seal()
    retrieval_log = []

    # Target-specific exposure caps: ALL exposures on primary target GJ4333 (783), up to 4/night on others (typical polarimetric sequence = 4 exp!)
    target_order = ["GJ4333", "GJ3378", "Gl251", "GJ1002", "GJ1286", "GJ 486", "Gl411", "Gl15A", "Gl514", "Gl412A"]
    sp_data = {}
    for tgt in target_order:
        cap = 0 if tgt == "GJ4333" else 2
        raw = fetch_spirou_target_headers(tgt, max_per_night=cap, retrieval_log=retrieval_log)
        sp_data[tgt] = build_nightly_rv(raw, tgt, use_drift=True)

    (LOGS / "prong1_post_seal_retrieval_log.json").write_text(json.dumps({
        "seal_frozen_utc": frozen_utc,
        "seal_sha256": json.loads((PRED / "seal_prong1_lp462_spirou.json").read_text())["sha256"],
        "retrievals": retrieval_log,
    }, indent=2))

    print("\n=== BLIND PRONG 1 RESULTS: CARMENES DR1 -> PUBLIC CADC SPIRou APERO 0.7.295 ===", flush=True)
    rows = []
    for pred in payload["predictions"]:
        tgt = pred["spirou_target_name"]
        d = sp_data.get(tgt)
        if d is None or len(d) < 12:
            print(f"  [SKIP] {pred['star_name']} ({tgt}): insufficient SPIRou nights", flush=True)
            continue
        ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=False)
        gp_ev = eval_gp_fixed_phase(d, pred)
        mc, mp, pvals = vet_spirou_telemetry(d, pred)

        # Also check free-phase periodogram amplitude at exact frozen period under white + GP
        t_ref = float(pred["t_ref_bjd"])
        t_rel = d["bjd"].to_numpy() - t_ref
        om = 2.0 * np.pi * float(pred["freq_pred_dinv"])
        X0 = rve.build_X0(d, t_ref, pred.get("known_periods_subtracted", []) or [])
        X_free = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
        ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(d["rv"].to_numpy(), d["err"].to_numpy(), X0)
        llf, sjf, bf, _ = rve.fit_profile_jitter_loglik(d["rv"].to_numpy(), d["err"].to_numpy(), X_free)
        K_free = float(np.hypot(bf[-2], bf[-1]))
        phi_free = float(np.arctan2(-bf[-1], bf[-2]))
        dphi_deg = float(abs(np.degrees(np.arctan2(np.sin(phi_free - pred["phi_pred_rad"]), np.cos(phi_free - pred["phi_pred_rad"])))))

        rec = {
            "tier": pred["tier"],
            "carmenes_id": pred["carmenes_id"],
            "star_name": pred["star_name"],
            "spirou_target": tgt,
            "n_nights": int(len(d)),
            "n_exp_total": int(d["n_exp"].sum()),
            "rms_ms": round(float(d["rv"].std()), 2),
            "mad_ms": round(float(1.4826 * np.median(np.abs(d["rv"]))), 2),
            "P_pred": round(pred["period_pred_d"], 4),
            "sigma_P": round(pred["sigma_period_d"], 4),
            "K_pred": round(pred["K_pred_ms"], 2),
            "msini_me": round(pred["msini_pred_me"], 2),
            "K_hold_w": round(ev["K_hold_fixed"], 3),
            "se_K_w": round(ev["se_K_fixed"], 3),
            "z_fixed_w": round(ev["z_fixed"], 3),
            "p_fixed_1s": round(ev["p_fixed_1sided"], 5),
            "dlnl_prior_w": round(ev["dlnl_prior_marg"], 3),
            "z_prior_best": round(ev["z_prior_best"], 3),
            "K_free_w": round(K_free, 3),
            "dphi_deg": round(dphi_deg, 1),
            "ctrl_z_flip": round(ev["ctrl_z_signflip"], 3),
            "ctrl_z_quad": round(ev["ctrl_z_quad90"], 3),
            **gp_ev,
            "min_tel_col": mc,
            "min_tel_p": round(mp, 5),
        }
        rows.append(rec)
        print(
            f"  [{pred['tier']:28s}] {pred['star_name']:13s} ({tgt:7s} n={len(d):3d}/{int(d['n_exp'].sum()):3d} RMS={rec['rms_ms']:5.2f}) "
            f"| P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f} -> W:{rec['K_hold_w']:+5.2f}+/-{rec['se_K_w']:.2f} (z={rec['z_fixed_w']:+5.2f}, dL_pr={rec['dlnl_prior_w']:+5.2f}) "
            f"| GP:{rec['K_gp_fix_ms']:+5.2f}+/-{rec['se_K_gp_ms']:.2f} (z={rec['z_gp_fix']:+5.2f}, dL={rec['dlnl_gp_fixed']:+5.2f}, sj={rec['gp_sj_ms']:.2f}) "
            f"| quad={rec['ctrl_z_quad']:+5.2f} tel={mc}:{mp:.4f}",
            flush=True,
        )

    df_res = pd.DataFrame(rows)
    df_res.to_csv(REPORTS / "prong1_lp462_spirou_blind_results.csv", index=False)
    print(f"\nSaved reports/prong1_lp462_spirou_blind_results.csv ({len(df_res)} tests)", flush=True)


if __name__ == "__main__":
    main()
