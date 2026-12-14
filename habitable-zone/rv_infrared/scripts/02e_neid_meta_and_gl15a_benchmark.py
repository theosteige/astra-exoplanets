#!/usr/bin/env python3
"""Step 2e:
1) NEID TAP (neidl2) metadata-only audit using numeric qrad/qdecd and obstype/program (NO RVs!).
2) Benchmark CADC APERO 0.7.295 v.fits HTTP-Range streaming (max 2 workers, 0 FITS saved) on
   KNOWN POSITIVE CONTROL Gl15A (GJ 15 A b, P=11.44 d, K=1.68 m/s) to validate RV_CORR vs MKT_ARV
   precision, sign convention, BJD alignment, and activity telemetry BEFORE sealing LP 462-27!"""
import concurrent.futures
import io
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
DATA.mkdir(parents=True, exist_ok=True)
REPORTS.mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
import rv_engine as rve

NEID_TAP = "https://neid.ipac.caltech.edu/TAP/sync"
CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
CADC_RAVEN = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/"


def audit_neid_public_science():
    print("=== 1. NEID TAP (neidl2) PUBLIC SCIENCE METADATA AUDIT ===", flush=True)
    out = {}
    for label, q in [
        ("by_obstype", "SELECT obstype, COUNT(*) AS n FROM neidl2 GROUP BY obstype ORDER BY n DESC"),
        ("by_sciobj_top30", "SELECT TOP 30 sciobj, COUNT(*) AS n, MIN(obsdate) AS dmin, MAX(obsdate) AS dmax, AVG(qrad) AS ra, AVG(qdecd) AS dec FROM neidl2 WHERE obstype='Sci' AND sciobj IS NOT NULL GROUP BY sciobj ORDER BY n DESC"),
        ("lp462_27_cone", "SELECT qobject, object, sciobj, qrad, qdecd, obsdate, exptime, program FROM neidl2 WHERE qrad BETWEEN 350.30 AND 350.52 AND qdecd BETWEEN 17.20 AND 17.40"),
        ("lp462_27_tcs", "SELECT qobject, object, sciobj, tcsrad, tcsdecd, obsdate, exptime, program FROM neidl2 WHERE tcsrad BETWEEN 350.30 AND 350.52 AND tcsdecd BETWEEN 17.20 AND 17.40"),
        ("by_program_top20", "SELECT TOP 20 program, COUNT(*) AS n FROM neidl2 WHERE obstype='Sci' GROUP BY program ORDER BY n DESC"),
    ]:
        try:
            r = requests.get(NEID_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
            if r.status_code == 200:
                df = pd.read_csv(io.BytesIO(r.content))
                out[label] = df.to_dict(orient="records")
                print(f"\n[{label}] ({len(df)} rows):", flush=True)
                print(df.head(20).to_string(index=False), flush=True)
            else:
                out[label] = f"http_{r.status_code}: {r.text[:200]}"
                print(f"\n[{label}] HTTP {r.status_code}: {r.text[:200]}", flush=True)
        except Exception as e:
            out[label] = str(e)
            print(f"\n[{label}] ERR: {e}", flush=True)
    return out


def parse_vfits_headers_range(uri: str, session: requests.Session) -> dict:
    """Stream ONLY HDU0+HDU1 headers (~173 KB) of a CADC APERO v.fits via HTTP Range (0 FITS saved)."""
    url = CADC_RAVEN + uri
    for byte_max in (172799, 287999):
        try:
            r = session.get(url, headers={"Range": f"bytes=0-{byte_max}"}, timeout=25)
            if r.status_code not in (200, 206):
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
                continue
            h1, off2 = read_hdr(buf, off1)
            if h1 is None:
                continue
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
                "object": str(h1.get("DRSOBJN", h0.get("OBJECT", ""))),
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
                "ccf_mask": str(h1.get("CCFMASK", "")),
            }
        except Exception as e:
            return {"uri": uri, "ok": False, "err": str(e)[:80]}
    return {"uri": uri, "ok": False, "err": "incomplete_header"}


def benchmark_gl15a_positive_control():
    """Positive control benchmark on Gl15A (GJ 15 A b: P=11.44 d, K=1.68 m/s)."""
    print("\n=== 2. POSITIVE CONTROL BENCHMARK: CADC APERO 0.7.295 v.fits ON Gl15A (GJ 15 A b) ===", flush=True)
    # Query unique public v.fits URIs for Gl15A (productID LIKE '%v' avoids duplicate 472KB 'e' plane link!)
    q = (
        "SELECT o.obsID, o.target_name, p.productID, p.time_bounds_lower, p.dataRelease, a.uri "
        "FROM caom2.Observation AS o "
        "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        "JOIN caom2.Artifact AS a ON p.planeID = a.planeID "
        "WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
        "AND INTERSECTS(CIRCLE('ICRS', 4.59535, 44.02295, 0.035), p.position_bounds) = 1 "
        "AND p.productID LIKE '%v' AND a.uri LIKE '%v.fits' AND p.dataRelease <= '2026-12-13' "
        "ORDER BY p.time_bounds_lower ASC"
    )
    r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=45)
    r.raise_for_status()
    meta = pd.read_csv(io.BytesIO(r.content)).drop_duplicates(subset=["uri"]).reset_index(drop=True)
    meta["night"] = np.floor(meta["time_bounds_lower"]).astype(int)
    print(f"Gl15A public v.fits: {len(meta)} exposures across {meta['night'].nunique()} nights (MJD {meta['time_bounds_lower'].min():.1f}-{meta['time_bounds_lower'].max():.1f})", flush=True)

    # Sample up to 1 exposure per night (first exposure per night or all if <=250; Gl15A is bright, let's take 1 per night across all nights for fast benchmark!)
    sample_uris = meta.groupby("night").first()["uri"].tolist()
    print(f"Streaming Range headers (max 2 workers, 0 FITS saved) for {len(sample_uris)} nightly Gl15A exposures...", flush=True)
    t0 = time.time()
    sess = requests.Session()
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(parse_vfits_headers_range, u, sess) for u in sample_uris]
        for f in concurrent.futures.as_completed(futs):
            rows.append(f.result())
    df = pd.DataFrame(rows)
    ok = df[df["ok"]].copy().sort_values("bjd").reset_index(drop=True)
    print(f"Fetched {len(ok)}/{len(sample_uris)} headers in {time.time()-t0:.1f}s | versions={ok['version'].value_counts().to_dict()}", flush=True)
    ok.to_csv(DATA / "posctrl_gl15a_spirou_vfits_headers.csv", index=False)

    # Load frozen CARMENES Prong C prediction for GJ 15 A b!
    pc = json.loads((WORKSPACE / "rv_coord/predictions/frozen_predictions_prongC.json").read_text())
    pred = [p for p in pc["predictions"] if p["carmenes_id"] == "J00183+440"][0]

    results = {}
    for label, col, scale in [
        ("RV_CORR_ms", "rv_corr_kms", 1000.0),
        ("RV_OBJ_ms", "rv_obj_kms", 1000.0),
        ("MKT_ARV_ms", "mkt_arv_ms", 1.0),
    ]:
        sub = ok.dropna(subset=["bjd", col]).copy()
        rv = sub[col].to_numpy() * scale
        med = float(np.median(rv))
        mad = 1.4826 * float(np.median(np.abs(rv - med)))
        keep = np.abs(rv - med) <= max(5.0 * mad, 50.0)
        sub = sub[keep].copy().reset_index(drop=True)
        rv = sub[col].to_numpy() * scale - np.median(sub[col].to_numpy() * scale)
        err = sub["mkt_aerv_ms"].fillna(2.5).clip(lower=1.0, upper=15.0).to_numpy() if label == "MKT_ARV_ms" else np.full(len(sub), 2.5)
        d_ev = pd.DataFrame({
            "bjd": sub["bjd"].to_numpy(),
            "rv": rv,
            "err": err,
            "group": "SPIROU_" + sub["version"].fillna("v").astype(str),
            "berv": sub["berv"].to_numpy(),
            "ccf_fwhm": sub["ccf_fwhm"].to_numpy(),
            "ccf_bis": sub["ccf_bis"].to_numpy(),
            "ccf_cont": sub["ccf_cont"].to_numpy(),
            "tlpeh2o": sub["tlpeh2o"].to_numpy(),
        })
        ev = rve.eval_holdout_prediction(d_ev, pred, run_sign_controls=True, run_gp_check=False)
        results[label] = {
            "n_nights": int(len(d_ev)),
            "rms_ms": round(float(np.std(rv)), 3),
            "mad_ms": round(float(1.4826 * np.median(np.abs(rv))), 3),
            **(ev or {}),
        }
        print(
            f"  [Gl15A {label:11s}] n={len(d_ev):3d} RMS={np.std(rv):5.2f} MAD={1.4826*np.median(np.abs(rv)):5.2f} m/s "
            f"| K_pred={pred['K_pred_ms']:.2f} -> K_hold={ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:.2f} "
            f"| z={ev['z_fixed']:+5.2f} (p={ev['p_fixed_1sided']:.5f}) dlnL_pr={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
            f"| flip={ev['ctrl_z_signflip']:+5.2f} quad={ev['ctrl_z_quad90']:+5.2f}",
            flush=True,
        )
    return results


def main():
    neid = audit_neid_public_science()
    gl15a = benchmark_gl15a_positive_control()
    (REPORTS / "neid_and_gl15a_spirou_benchmark.json").write_text(json.dumps({"neid": neid, "gl15a_spirou_benchmark": gl15a}, indent=2, default=str))
    print("\nSaved reports/neid_and_gl15a_spirou_benchmark.json", flush=True)


if __name__ == "__main__":
    main()
