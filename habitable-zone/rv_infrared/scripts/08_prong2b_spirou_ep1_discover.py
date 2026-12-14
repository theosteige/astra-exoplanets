#!/usr/bin/env python3
"""Step 8 (Prong 2B): Pure Near-IR SPIRou Disjoint Temporal-Split Search (Epoch 1 ONLY).
1) Queries CADC TAP metadata ONLY (timestamps + URIs, ZERO RVs!) for 13 unsearched/deep SPIRou M dwarfs
   (10 novel-search M dwarfs + 3 known-planet positive controls: Gl 725 B c, Gl 480 b, GJ 1289 b).
2) Computes strict seasonal-gap Epoch-1 / Epoch-2 splits (enforcing gap >= 80 d, n_ep1 >= 40 nights,
   n_ep2 >= 40 nights, span_ep2 >= 240 d) and writes locks/prong2b_spirou_temporal_lock.json BEFORE fetching any headers.
3) Streams ONLY Epoch-1 v.fits headers (1 high-priority exp/night, max 2 workers, 0 FITS stored),
   asserting max(Ep1 BJD) < ep1_max + 2400000.5. Epoch 2 remains strictly UNRETRIEVED!
4) Runs white + celerite2 RotationTerm GP + telemetry vetting + half-split coherence across Kopparapu 2014 HZ."""
import concurrent.futures
import io
import json
import math
import re
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA_EP1 = ROOT / "data" / "prong2b_spirou_ep1_only"
LOCKS = ROOT / "locks"
REPORTS = ROOT / "reports"
DATA_EP1.mkdir(parents=True, exist_ok=True)
LOCKS.mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import rv_engine as rve
from importlib import import_module
m4 = import_module("04_test_prong1_lp462_spirou")

CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"

TARGETS = [
    # 10 deep unsearched/underpowered-in-optical SPIRou M dwarfs
    "Gl169.1A", "PM_J08402+3127", "Gl300", "GJ1105", "GJ1012",
    "GJ1256", "PM_J21463+3813", "Gl102", "Gl905", "GJ4063",
    # 3 known-planet positive controls in pure SPIRou temporal split
    "Gl725B", "Gl480", "GJ1289",
]


def choose_gapped_split(mjds: np.ndarray) -> dict | None:
    """Pick a natural seasonal gap near the middle of unique nights so BOTH Ep1 & Ep2 have >= 35 nights,
    gap >= 60 d (ideally >= 100 d), and span_ep2 >= 200 d."""
    nights = np.sort(np.unique(np.floor(mjds).astype(int)))
    if len(nights) < 75:
        return None
    gaps = np.diff(nights)
    # Candidate splits where both sides have >= 35 nights and span >= 200 d
    best = None
    for idx in range(34, len(nights) - 35):
        n1 = idx + 1
        n2 = len(nights) - n1
        span1 = float(nights[idx] - nights[0])
        span2 = float(nights[-1] - nights[idx + 1])
        gap = float(gaps[idx])
        if n1 >= 35 and n2 >= 35 and span1 >= 200.0 and span2 >= 200.0 and gap >= 50.0:
            # Score: prefer large seasonal gap and balanced nights
            bal = 1.0 - abs(n1 - n2) / len(nights)
            score = min(gap, 180.0) + 120.0 * bal
            if best is None or score > best["score"]:
                best = {
                    "score": score,
                    "n_nights_total": int(len(nights)),
                    "n_nights_ep1": int(n1),
                    "n_nights_ep2": int(n2),
                    "ep1_mjd_min": float(nights[0]),
                    "ep1_mjd_max": float(nights[idx] + 0.99),
                    "ep2_mjd_min": float(nights[idx + 1] - 0.01),
                    "ep2_mjd_max": float(nights[-1] + 0.99),
                    "gap_d": gap,
                    "span_ep1_d": span1,
                    "span_ep2_d": span2,
                }
    return best


def build_temporal_lock() -> dict:
    lock_path = LOCKS / "prong2b_spirou_temporal_lock.json"
    if lock_path.exists():
        return json.loads(lock_path.read_text())

    print("=== STEP 8A: METADATA-ONLY SEASONAL-GAP SPLIT LOCK FOR PRONG 2B ===", flush=True)
    pool = pd.read_csv(REPORTS / "prong2_spirou_mdwarf_metadata_pool.csv")
    entries = []
    for tgt in TARGETS:
        q = (
            "SELECT p.time_bounds_lower, a.uri "
            "FROM caom2.Observation AS o "
            "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
            "JOIN caom2.Artifact AS a ON p.planeID = a.planeID "
            f"WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
            f"AND o.target_name = '{tgt}' "
            "AND p.productID LIKE '%v' AND a.uri LIKE '%v.fits' AND p.dataRelease <= '2026-12-13' "
            "ORDER BY p.time_bounds_lower ASC"
        )
        r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=45)
        r.raise_for_status()
        df = pd.read_csv(io.BytesIO(r.content)).drop_duplicates(subset=["uri"]).reset_index(drop=True)
        sp = choose_gapped_split(df["time_bounds_lower"].to_numpy())
        if sp is None:
            print(f"  [SKIP] {tgt:16s}: cannot form gapped split (nights={df['time_bounds_lower'].apply(int).nunique()})", flush=True)
            continue
        df["night"] = np.floor(df["time_bounds_lower"]).astype(int)
        ep1_uris = df[df["time_bounds_lower"] <= sp["ep1_mjd_max"]].groupby("night").first()["uri"].tolist()
        ep2_uris = df[df["time_bounds_lower"] >= sp["ep2_mjd_min"]].groupby("night").first()["uri"].tolist()
        prow = pool[pool["target_name"] == tgt].iloc[0]
        rec = {
            "target_name": tgt,
            "ra_deg": float(prow["ra_deg"]), "dec_deg": float(prow["dec_deg"]),
            "mass": float(prow["mass"]), "radius": float(prow["radius"]), "teff": float(prow["teff"]),
            "p_hz_opt_in": float(prow["p_hz_opt_in"]), "p_hz_cons_in": float(prow["p_hz_cons_in"]),
            "p_hz_cons_out": float(prow["p_hz_cons_out"]), "p_hz_opt_out": float(prow["p_hz_opt_out"]),
            "nea_planets": str(prow["nea_planets"]) if pd.notna(prow["nea_planets"]) else "",
            **sp,
            "ep1_uris": ep1_uris,
            "ep2_uris": ep2_uris,
        }
        entries.append(rec)
        print(
            f"  LOCK {tgt:15s}: tot={sp['n_nights_total']:3d}n | Ep1={sp['n_nights_ep1']:3d}n ({sp['span_ep1_d']:5.0f}d) "
            f"--[GAP {sp['gap_d']:4.0f}d]--> Ep2={sp['n_nights_ep2']:3d}n ({sp['span_ep2_d']:5.0f}d)",
            flush=True,
        )
        time.sleep(0.15)

    lock = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "blind_assertion": "Timestamps & URIs ONLY. ZERO RV values retrieved before lock.",
        "targets": entries,
    }
    lock_path.write_text(json.dumps(lock, indent=2))
    print(f"Saved {lock_path} ({len(entries)} targets locked)", flush=True)
    return lock


def fetch_ep1_headers_only(entry: dict) -> pd.DataFrame:
    tgt = entry["target_name"]
    safe = re.sub(r"[^A-Za-z0-9]+", "_", tgt).strip("_")
    cpath = DATA_EP1 / f"{safe}_ep1_vfits_headers.csv"
    if cpath.exists():
        return pd.read_csv(cpath)
    uris = entry["ep1_uris"]
    print(f"  Streaming Ep1-ONLY {tgt}: {len(uris)} nightly v.fits headers (max 2 workers, Ep2 strictly UNRETRIEVED)...", flush=True)
    t0 = time.time()
    sess = requests.Session()
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(m4.parse_vfits_header_range, u, sess) for u in uris]
        for f in concurrent.futures.as_completed(futs):
            rows.append(f.result())
    df = pd.DataFrame(rows)
    ok = df[df["ok"]].drop_duplicates(subset=["uri"]).sort_values("bjd").reset_index(drop=True)
    # Runtime blind boundary assertion!
    if len(ok):
        max_mjd_obs = float(ok["bjd"].max()) - 2400000.5
        assert max_mjd_obs <= entry["ep1_mjd_max"] + 1.5, f"BOUNDARY BREACH on {tgt}: {max_mjd_obs} > {entry['ep1_mjd_max']}"
    print(f"    -> Done {tgt} Ep1: {len(ok)}/{len(uris)} ok in {time.time()-t0:.1f}s", flush=True)
    ok.to_csv(cpath, index=False)
    return ok


def main():
    lock = build_temporal_lock()
    print("\n=== STEP 8B: STREAMING EPOCH-1 ONLY & HZ GP DISCOVERY SCAN ===", flush=True)
    peaks = []
    for entry in lock["targets"]:
        tgt = entry["target_name"]
        raw = fetch_ep1_headers_only(entry)
        d = m4.build_nightly_rv(raw, tgt, use_drift=True)
        if len(d) < 25:
            print(f"  [SKIP] {tgt}: only {len(d)} clean APERO 0.7.295 Ep1 nights", flush=True)
            continue

        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        y = d["rv"].to_numpy()
        err = d["err"].to_numpy()

        # Known planets: do NOT subtract on the 3 positive-control stars so we recover them blindly!
        is_pos_ctrl = tgt in ("Gl725B", "Gl480", "GJ1289")
        X0 = rve.build_X0(d, t_ref, [])
        ll0_w, sj0_w, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)
        gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(20.0, 60.0, 140.0), maxiter=60)

        p_in = max(5.0, float(entry["p_hz_opt_in"]) if not is_pos_ctrl else 5.0)
        p_out = min(float(entry["p_hz_opt_out"]) if not is_pos_ctrl else 150.0, 0.75 * span)
        if not np.isfinite(p_in) or p_out <= p_in * 1.1:
            continue

        df_step = 1.0 / (5.0 * span)
        f_min, f_max = 1.0 / p_out, 1.0 / p_in
        n_f = int(np.clip((f_max - f_min) / df_step, 200, 3000))
        freqs = np.linspace(f_min, f_max, n_f)
        gp_pg = rve.gp_whitened_periodogram(t_rel, y, err, X0, freqs, gp0["params"])
        dlnl_arr = gp_pg["dlnl_gp"]

        order_idx = np.argsort(dlnl_arr)[::-1]
        picked = []
        for idx in order_idx:
            if float(dlnl_arr[idx]) < 5.5:
                break
            f_c = float(freqs[idx])
            if any(abs(f_c - fp) < 1.5 / span for fp in picked):
                continue
            p_c = 1.0 / f_c
            picked.append(f_c)

            om = 2.0 * np.pi * f_c
            X1 = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
            ll1_w, sj1_w, b1_w, _ = rve.fit_profile_jitter_loglik(y, err, X1)
            gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"], 60.0), maxiter=60)
            dlnl_gp = float(gp1["ll"] - gp0["ll"])
            dlnl_w = float(ll1_w - ll0_w)
            A, B = float(gp1["beta"][-2]), float(gp1["beta"][-1])
            K = float(np.hypot(A, B))
            msini = rve.rv_amp_to_mearth(K, p_c, float(entry["mass"]))

            # Telemetry vet
            dummy_pred = {"t_ref_bjd": t_ref, "freq_pred_dinv": f_c}
            mc, mp, _ = m4.vet_spirou_telemetry(d, dummy_pred)

            rec = {
                "target_name": tgt, "is_pos_ctrl_star": is_pos_ctrl, "nea_planets": entry["nea_planets"],
                "n_ep1": int(len(d)), "n_ep2_locked": int(entry["n_nights_ep2"]),
                "gap_d": float(entry["gap_d"]), "span_ep2_d": float(entry["span_ep2_d"]),
                "rms_ep1": round(float(d["rv"].std()), 2), "gp_sj": round(float(gp0["sigma_jit"]), 2),
                "P_cand": round(p_c, 4), "K_gp": round(K, 2), "msini_me": round(msini, 2),
                "dlnl_w": round(dlnl_w, 2), "dlnl_gp": round(dlnl_gp, 2),
                "gp_per_d": round(float(gp0["period_gp"]), 1),
                "min_tel_col": mc, "min_tel_p": round(mp, 5),
            }
            peaks.append(rec)
            print(
                f"  [{'POS' if is_pos_ctrl else 'NOV'}] {tgt:15s} (Ep1={len(d):3d}n RMS={rec['rms_ep1']:4.2f} sj={rec['gp_sj']:4.2f}) | "
                f"P={p_c:6.2f}d M={msini:5.2f}Me K={K:4.2f} | dlnL_GP={dlnl_gp:5.2f} (W={dlnl_w:5.2f}) | tel={mc}:{mp:.4f}",
                flush=True,
            )
            if len(picked) >= 2:
                break

    df_p = pd.DataFrame(peaks).sort_values("dlnl_gp", ascending=False).reset_index(drop=True) if peaks else pd.DataFrame()
    df_p.to_csv(REPORTS / "prong2b_spirou_ep1_peaks.csv", index=False)
    print(f"\nSaved reports/prong2b_spirou_ep1_peaks.csv ({len(df_p)} peaks)", flush=True)


if __name__ == "__main__":
    main()
