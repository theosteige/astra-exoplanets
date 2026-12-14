#!/usr/bin/env python3
"""
Step 4A: Rate-limited (<= 1.9 req/s), zero-FITS-disk HTTP Range header fetcher
for STRICTLY Epoch 1 (Discovery) exposures defined in protocol_and_split_lock.json.

NEVER fetches any Epoch 2 exposure!
Enforces:
  - Single CPU worker, sequential requests, min spacing 0.53 s (<= 1.89 req/s)
  - Hard free-disk guard (>= 13.2 GiB free) and ./rv_south size guard (<= 110 MiB)
  - Hard cumulative network byte cap (<= 6.0 GB) logged in data/network_budget_ledger.json
  - Exact UTC retrieval timestamps logged per exposure for post-seal audit
"""

import argparse
import hashlib
import json
import os
import re
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(".").resolve()
LOCK_PATH = ROOT / "rv_south" / "protocol" / "protocol_and_split_lock.json"
SHA_PATH = ROOT / "rv_south" / "protocol" / "protocol_and_split_lock.sha256"
DATA_DIR = ROOT / "rv_south" / "data" / "ep1"
DATA_DIR.mkdir(parents=True, exist_ok=True)
LEDGER_PATH = ROOT / "rv_south" / "data" / "network_budget_ledger.json"

MIN_REQ_INTERVAL = 0.53  # <= 1.89 req/s (strictly <= 2 req/s)
MIN_FREE_GIB = 13.2
MAX_DIR_MIB = 110.0
MAX_NET_BYTES = int(6.0 * 1024**3)  # hard stop below 7 GB cap


def safe_slug(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_-]+", "_", name).strip("_")


def verify_seal0():
    expected = SHA_PATH.read_text().strip().split()[0]
    actual = hashlib.sha256(LOCK_PATH.read_bytes()).hexdigest()
    if expected != actual:
        raise RuntimeError(f"SEAL 0 INTEGRITY FAILURE: {actual} != {expected}")
    return actual


def check_resource_guards(ledger: dict):
    st = os.statvfs(str(ROOT))
    free_gib = (st.f_bavail * st.f_frsize) / (1024**3)
    if free_gib < MIN_FREE_GIB:
        raise RuntimeError(f"FREE DISK GUARD TRIGGERED: {free_gib:.2f} GiB < {MIN_FREE_GIB} GiB")
    # Compute ./rv_south size
    total_sz = sum(p.stat().st_size for p in (ROOT / "rv_south").rglob("*") if p.is_file())
    dir_mib = total_sz / (1024**2)
    if dir_mib > MAX_DIR_MIB:
        raise RuntimeError(f"STORAGE GUARD TRIGGERED: rv_south = {dir_mib:.1f} MiB > {MAX_DIR_MIB} MiB")
    if ledger["total_bytes"] > MAX_NET_BYTES:
        raise RuntimeError(f"NETWORK GUARD TRIGGERED: {ledger['total_bytes']/1e9:.2f} GB > {MAX_NET_BYTES/1e9:.2f} GB")
    return free_gib, dir_mib


def load_ledger() -> dict:
    if LEDGER_PATH.exists():
        return json.loads(LEDGER_PATH.read_text())
    return {"total_bytes": 0, "total_requests": 0, "events": []}


def save_ledger(ledger: dict):
    LEDGER_PATH.write_text(json.dumps(ledger, indent=2))


class RateLimitedSession:
    def __init__(self, ledger: dict):
        self.sess = requests.Session()
        self.sess.headers.update({"User-Agent": "rv_south-eso-p3-research/1.0"})
        self.last_t = 0.0
        self.ledger = ledger

    def get(self, url: str, headers=None, timeout=30):
        now = time.monotonic()
        wait = MIN_REQ_INTERVAL - (now - self.last_t)
        if wait > 0:
            time.sleep(wait)
        self.last_t = time.monotonic()
        r = self.sess.get(url, headers=headers, timeout=timeout)
        self.ledger["total_bytes"] += len(r.content)
        self.ledger["total_requests"] += 1
        return r


def parse_fits_hdr_from_bytes(buf: bytes):
    txt = buf.decode("ascii", errors="ignore")
    idx = txt.find("END" + " " * 77)
    if idx < 0:
        return None
    try:
        return fits.Header.fromstring(txt[: idx + 80])
    except Exception:
        return None


def extract_bis_hdr_from_harpstar(buf: bytes):
    """Walk uncompressed tar members in memory and return FITS Header of *_bis_*_A.fits (or *_ccf_*_A.fits)."""
    off = 0
    n = len(buf)
    fallback_hdr = None
    while off + 512 <= n:
        thdr = buf[off : off + 512]
        name = thdr[:100].split(b"\x00")[0].decode("ascii", errors="ignore").strip()
        if not name:
            break
        sz_raw = thdr[124:136].split(b"\x00")[0].strip()
        try:
            sz = int(sz_raw, 8) if sz_raw else 0
        except ValueError:
            break
        data_start = off + 512
        if ("_bis_" in name or "_ccf_" in name) and name.endswith(".fits"):
            hdr = parse_fits_hdr_from_bytes(buf[data_start : min(n, data_start + max(sz, 260000))])
            if hdr is not None:
                if "_bis_" in name:
                    return hdr, name
                if fallback_hdr is None:
                    fallback_hdr = (hdr, name)
        step = 512 + ((sz + 511) // 512) * 512
        off += step
    if fallback_hdr is not None:
        return fallback_hdr
    return None, ""


def dp_plus_ms(dp_id: str, ms: int) -> str:
    ts = dp_id[4:]
    dt = datetime.strptime(ts, "%Y-%m-%dT%H:%M:%S.%f") + timedelta(milliseconds=ms)
    return "ADP." + dt.strftime("%Y-%m-%dT%H:%M:%S.%f")[:-3]


def fetch_harps_row(rl: RateLimitedSession, rec: dict) -> dict:
    dp = rec["dp_id"]
    t_min = float(rec["t_min"])
    utc_now = datetime.now(timezone.utc).isoformat()

    # Fast path: dp_id + 1 ms -> ANCILLARY.HARPSTAR, verify MJD-OBS matches t_min within 0.002 d
    hdr = None
    member_name = ""
    aux_dp = dp_plus_ms(dp, 1)
    for try_dp in [aux_dp]:
        try:
            r = rl.get(f"https://dataportal.eso.org/dataportal_new/file/{try_dp}", headers={"Range": "bytes=0-311295"})
            if r.status_code in (200, 206):
                h, mname = extract_bis_hdr_from_harpstar(r.content)
                if h is not None:
                    mjd_h = float(h.get("MJD-OBS", -1.0))
                    if abs(mjd_h - t_min) < 0.003:
                        hdr, member_name = h, mname
        except Exception:
            pass

    # Fallback: query DataLink for exact ANCILLARY.HARPSTAR dp_id
    if hdr is None:
        try:
            dl = rl.get(f"https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?{dp}")
            if dl.status_code == 200:
                m = re.search(r"file/(ADP\.[0-9T:\.-]+).*?ANCILLARY\.HARPSTAR", dl.text, re.S)
                if m:
                    aux_dp = m.group(1)
                    r = rl.get(f"https://dataportal.eso.org/dataportal_new/file/{aux_dp}", headers={"Range": "bytes=0-311295"})
                    if r.status_code in (200, 206):
                        h, mname = extract_bis_hdr_from_harpstar(r.content)
                        if h is not None:
                            hdr, member_name = h, mname
        except Exception:
            pass

    if hdr is None:
        return {
            "dp_id": dp, "instrument": "HARPS", "night": int(rec["night"]), "t_min": t_min,
            "snr_meta": float(rec["snr"]), "status": "NO_CCF_HDR", "retrieved_utc": utc_now,
        }

    def g(k, default=np.nan):
        v = hdr.get(k, default)
        try:
            return float(v)
        except Exception:
            return default

    return {
        "dp_id": dp,
        "aux_dp_id": aux_dp,
        "instrument": "HARPS",
        "night": int(rec["night"]),
        "t_min": t_min,
        "mjd_obs": g("MJD-OBS"),
        "bjd": g("ESO DRS BJD"),
        "berv": g("ESO DRS BERV"),
        "exptime": g("EXPTIME"),
        "snr_meta": float(rec["snr"]),
        "rv_kms": g("ESO DRS CCF RVC"),
        "rv_raw_kms": g("ESO DRS CCF RV"),
        "rv_err_ms": g("ESO DRS DVRMS"),
        "ccf_noise_kms": g("ESO DRS CCF NOISE"),
        "fwhm": g("ESO DRS CCF FWHM"),
        "contrast": g("ESO DRS CCF CONTRAST"),
        "bis": g("ESO DRS BIS SPAN"),
        "flux_asym": np.nan,
        "ccf_mask": str(hdr.get("ESO DRS CCF MASK", "")),
        "ccf_lines": g("ESO DRS CCF LINES"),
        "drift_rv_ms": g("ESO DRS DRIFT RV USED"),
        "drift_noise_ms": g("ESO DRS DRIFT NOISE"),
        "drift_qc": str(hdr.get("ESO DRS DRIFT QC", "")),
        "pipe_id": str(hdr.get("ESO DRS VERSION", "HARPS_DRS")),
        "status": "OK",
        "retrieved_utc": utc_now,
    }


def fetch_nirps_row(rl: RateLimitedSession, rec: dict) -> dict:
    """
    Fetch TELLURIC-CORRECTED NIRPS CCF header (PRO CATG = CCF_TELL_CORR_A)
    from ANCILLARY.CCF (fast path: dp_id + 2 ms; fallback: ESO DataLink).
    Note: SCIENCE.SPECTRUM (S1D_FINAL_A, +0 ms) contains UNCORRECTED telluric CCF (~30 m/s RMS),
    whereas ANCILLARY.CCF (CCF_TELL_CORR_A, +2 ms) contains the H2O/CH4/CO2/O2 telluric-corrected CCF!
    """
    dp = rec["dp_id"]
    t_min = float(rec["t_min"])
    utc_now = datetime.now(timezone.utc).isoformat()
    hdr = None
    aux_dp = dp_plus_ms(dp, 2)

    # Fast path: dp_id + 2 ms -> ANCILLARY.CCF (verify PRO CATG contains CCF and MJD matches)
    try:
        r = rl.get(f"https://dataportal.eso.org/dataportal_new/file/{aux_dp}", headers={"Range": "bytes=0-172799"})
        if r.status_code in (200, 206):
            h = parse_fits_hdr_from_bytes(r.content)
            if h is not None:
                catg = str(h.get("ESO PRO CATG", ""))
                mjd_h = float(h.get("MJD-OBS", -1.0))
                if "CCF" in catg and abs(mjd_h - t_min) < 0.003:
                    hdr = h
    except Exception:
        pass

    # Fallback: ESO DataLink -> ANCILLARY.CCF
    if hdr is None:
        try:
            dl = rl.get(f"https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?{dp}")
            if dl.status_code == 200:
                m = re.search(r"file/(ADP\.[0-9T:\.-]+).*?ANCILLARY\.CCF", dl.text, re.S)
                if m:
                    aux_dp = m.group(1)
                    r = rl.get(f"https://dataportal.eso.org/dataportal_new/file/{aux_dp}", headers={"Range": "bytes=0-172799"})
                    if r.status_code in (200, 206):
                        h = parse_fits_hdr_from_bytes(r.content)
                        if h is not None:
                            hdr = h
        except Exception:
            pass

    if hdr is None:
        return {
            "dp_id": dp, "instrument": "NIRPS", "night": int(rec["night"]), "t_min": t_min,
            "snr_meta": float(rec["snr"]), "status": "HDR_FAIL", "retrieved_utc": utc_now,
        }

    def g(k, default=np.nan):
        v = hdr.get(k, default)
        try:
            return float(v)
        except Exception:
            return default

    rv_err_kms = g("ESO QC CCF RV ERROR")
    catg = str(hdr.get("ESO PRO CATG", ""))
    return {
        "dp_id": dp,
        "aux_dp_id": aux_dp,
        "instrument": "NIRPS",
        "night": int(rec["night"]),
        "t_min": t_min,
        "mjd_obs": g("MJD-OBS"),
        "bjd": g("ESO QC BJD"),
        "berv": g("ESO QC BERV"),
        "exptime": g("EXPTIME"),
        "snr_meta": float(rec["snr"]),
        "snr_avg": g("ESO QC SNR AVG"),
        "rv_kms": g("ESO QC CCF RV"),
        "rv_raw_kms": g("ESO QC CCF RV"),
        "rv_err_ms": rv_err_kms * 1000.0 if np.isfinite(rv_err_kms) else np.nan,
        "ccf_noise_kms": rv_err_kms,
        "fwhm": g("ESO QC CCF FWHM"),
        "contrast": g("ESO QC CCF CONTRAST"),
        "bis": g("ESO QC CCF BIS SPAN"),
        "flux_asym": g("ESO QC CCF FLUX ASYMMETRY"),
        "ccf_mask": str(hdr.get("ESO QC CCF MASK", "")),
        "ccf_lines": np.nan,
        "drift_rv_ms": g("ESO QC TELL H2O IWV"),
        "drift_noise_ms": g("ESO QC TELL CHECK"),
        "drift_qc": catg,
        "pipe_id": str(hdr.get("ESO PRO REC1 PIPE ID", "")),
        "status": "OK" if np.isfinite(g("ESO QC CCF RV")) else "NO_CCF_RV",
        "retrieved_utc": utc_now,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--targets", nargs="*", default=None, help="Optional subset of target_names to fetch")
    parser.add_argument("--roles", nargs="*", default=None, help="Optional subset of roles (positive_control, negative_control, discovery)")
    args = parser.parse_args()

    digest = verify_seal0()
    lock = json.loads(LOCK_PATH.read_text())
    print(f"Verified Seal 0 ({digest[:12]}...), frozen_utc={lock['frozen_utc']}")

    ledger = load_ledger()
    rl = RateLimitedSession(ledger)

    for t in lock["targets"]:
        tname = t["target_name"]
        if args.targets and tname not in args.targets:
            continue
        if args.roles and t["role"] not in args.roles:
            continue

        out_csv = DATA_DIR / f"{safe_slug(tname)}_ep1.csv"
        existing = {}
        if out_csv.exists():
            edf = pd.read_csv(out_csv)
            for _, er in edf.iterrows():
                if er.get("status") == "OK":
                    existing[str(er["dp_id"])] = er.to_dict()

        split_night = int(t["split"]["split_night_mjd"])
        ep1_h = t["ep1_dp_ids"]["HARPS"]
        ep1_n = t["ep1_dp_ids"]["NIRPS"]
        n_todo = sum(1 for r in ep1_h + ep1_n if r["dp_id"] not in existing)

        free_gib, dir_mib = check_resource_guards(ledger)
        if n_todo == 0:
            print(f"[SKIP cached] {tname} ({len(existing)} OK rows)")
            continue

        print(f"[FETCH Ep1] {tname} ({t['role']}): {len(ep1_h)} HARPS + {len(ep1_n)} NIRPS ({n_todo} new) | free={free_gib:.2f} GiB, rv_south={dir_mib:.1f} MiB, net={ledger['total_bytes']/1e6:.1f} MB", flush=True)
        rows = list(existing.values())
        t0 = time.time()
        n_ok_h = n_ok_n = 0

        for rec in ep1_h:
            assert int(rec["night"]) <= split_night, f"Epoch leak guard triggered on {tname}"
            if rec["dp_id"] in existing:
                n_ok_h += 1
                continue
            row = fetch_harps_row(rl, rec)
            if row["status"] == "OK":
                n_ok_h += 1
            rows.append(row)

        for rec in ep1_n:
            assert int(rec["night"]) <= split_night, f"Epoch leak guard triggered on {tname}"
            if rec["dp_id"] in existing:
                n_ok_n += 1
                continue
            row = fetch_nirps_row(rl, rec)
            if row["status"] == "OK":
                n_ok_n += 1
            rows.append(row)

        df_out = pd.DataFrame(rows).drop_duplicates(subset=["dp_id"]).sort_values(["instrument", "t_min"])
        df_out.to_csv(out_csv, index=False)
        ledger["events"].append({
            "utc": datetime.now(timezone.utc).isoformat(),
            "stage": "ep1_headers",
            "target": tname,
            "n_harps_ok": n_ok_h,
            "n_nirps_ok": n_ok_n,
            "cum_bytes": ledger["total_bytes"],
            "cum_requests": ledger["total_requests"],
        })
        save_ledger(ledger)
        print(f"  -> {tname} done in {time.time()-t0:.1f}s: HARPS OK={n_ok_h}/{len(ep1_h)}, NIRPS OK={n_ok_n}/{len(ep1_n)} | cum_net={ledger['total_bytes']/1e6:.1f} MB", flush=True)


if __name__ == "__main__":
    main()
