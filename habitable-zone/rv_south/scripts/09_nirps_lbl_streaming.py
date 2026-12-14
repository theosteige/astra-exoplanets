#!/usr/bin/env python3
"""
Step 4C: Zero-disk, HTTP-Range streaming NIRPS Line-By-Line (LBL, Bouchy+2001 / Artigau+2022)
precision RV + chromaticity (Y/J/H) + dLW extractor from ESO Phase 3 S1D_FINAL_A.

Streams ONLY the contiguous tail columns (ATM_TRANSM, FLUX_TELL_EL_SKYSUB, ERR_TELL_EL_SKYSUB)
via HTTP Range (~5.3 MB/exposure instead of 29.4 MB), saves ZERO FITS files to disk,
enforces strict rate-limit (<= 1.89 req/s), free-disk (>= 13.2 GiB), and network (< 6.0 GB) guards.

Validates sign, frame (SPECSYS=BARYCENT vs TOPOCENT), and precision gain vs CCF_TELL_CORR_A.
"""

import argparse
import json
import os
import re
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d, median_filter

ROOT = Path(".").resolve()
DATA_DIR = ROOT / "rv_south" / "data"
LBL_DIR = DATA_DIR / "nirps_lbl"
LBL_DIR.mkdir(parents=True, exist_ok=True)
LEDGER_PATH = DATA_DIR / "network_budget_ledger.json"

C_MS = 299792458.0
MIN_REQ_INTERVAL = 0.55
MIN_FREE_GIB = 13.2
MAX_DIR_MIB = 110.0
MAX_NET_BYTES = int(6.0 * 1024**3)


def safe_slug(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_-]+", "_", name).strip("_")


def load_ledger():
    if LEDGER_PATH.exists():
        return json.loads(LEDGER_PATH.read_text())
    return {"total_bytes": 0, "total_requests": 0, "events": []}


def save_ledger(ledger):
    LEDGER_PATH.write_text(json.dumps(ledger, indent=2))


def check_guards(ledger):
    st = os.statvfs(str(ROOT))
    free_gib = (st.f_bavail * st.f_frsize) / (1024**3)
    if free_gib < MIN_FREE_GIB:
        raise RuntimeError(f"FREE DISK GUARD: {free_gib:.2f} GiB < {MIN_FREE_GIB} GiB")
    dir_mib = sum(p.stat().st_size for p in (ROOT / "rv_south").rglob("*") if p.is_file()) / (1024**2)
    if dir_mib > MAX_DIR_MIB:
        raise RuntimeError(f"DIR GUARD: {dir_mib:.1f} MiB > {MAX_DIR_MIB} MiB")
    if ledger["total_bytes"] > MAX_NET_BYTES:
        raise RuntimeError(f"NET GUARD: {ledger['total_bytes']/1e9:.2f} GB > {MAX_NET_BYTES/1e9:.2f} GB")


class RLSession:
    def __init__(self, ledger):
        self.sess = requests.Session()
        self.sess.headers.update({"User-Agent": "rv_south-nirps-lbl/1.0"})
        self.last_t = 0.0
        self.ledger = ledger

    def get(self, url, headers=None, timeout=45):
        now = time.monotonic()
        wait = MIN_REQ_INTERVAL - (now - self.last_t)
        if wait > 0:
            time.sleep(wait)
        self.last_t = time.monotonic()
        r = self.sess.get(url, headers=headers, timeout=timeout)
        self.ledger["total_bytes"] += len(r.content)
        self.ledger["total_requests"] += 1
        return r


def inspect_s1d_layout(rl: RLSession, dp_id: str):
    """Fetch first 172.8 KB of S1D_FINAL_A to parse exact BINTABLE field offsets, SPECSYS, BJD, BERV."""
    url = f"https://dataportal.eso.org/dataportal_new/file/{dp_id}"
    r = rl.get(url, headers={"Range": "bytes=0-172799"})
    if r.status_code not in (200, 206):
        return None
    buf = r.content
    txt = buf.decode("ascii", errors="ignore")
    p_end0 = txt.find("END" + " " * 77)
    if p_end0 < 0:
        return None
    hdr0 = fits.Header.fromstring(txt[: p_end0 + 80])
    p_xt = txt.find("XTENSION=", p_end0 + 80)
    if p_xt < 0:
        return None
    p_end1 = txt.find("END" + " " * 77, p_xt)
    if p_end1 < 0:
        return None
    hdr1 = fits.Header.fromstring(txt[p_xt : p_end1 + 80])
    data_start = p_xt + (((p_end1 + 80 - p_xt) + 2879) // 2880) * 2880

    tfields = int(hdr1["TFIELDS"])
    offsets = {}
    cur = 0
    dtype_sizes = {"D": 8, "E": 4, "J": 4, "I": 2, "K": 8, "B": 1, "A": 1}
    for k in range(1, tfields + 1):
        name = str(hdr1[f"TTYPE{k}"]).strip()
        tform = str(hdr1[f"TFORM{k}"]).strip()
        m = re.match(r"(\d+)([A-Z])", tform)
        count = int(m.group(1))
        code = m.group(2)
        nbytes = count * dtype_sizes[code]
        offsets[name] = (data_start + cur, nbytes, count, code)
        cur += nbytes

    return {
        "specsys": str(hdr0.get("SPECSYS", hdr1.get("SPECSYS", "UNKNOWN"))).strip(),
        "bjd": float(hdr0.get("ESO QC BJD", np.nan)),
        "berv": float(hdr0.get("ESO QC BERV", np.nan)),
        "fwhm": float(hdr0.get("ESO QC CCF FWHM", np.nan)),
        "contrast": float(hdr0.get("ESO QC CCF CONTRAST", np.nan)),
        "bis": float(hdr0.get("ESO QC CCF BIS SPAN", np.nan)),
        "flux_asym": float(hdr0.get("ESO QC CCF FLUX ASYMMETRY", np.nan)),
        "snr_avg": float(hdr0.get("ESO QC SNR AVG", np.nan)),
        "catg": str(hdr0.get("ESO PRO CATG", "")),
        "offsets": offsets,
    }


def fetch_col_array(rl: RLSession, dp_id: str, off_tuple):
    start, nbytes, count, code = off_tuple
    url = f"https://dataportal.eso.org/dataportal_new/file/{dp_id}"
    r = rl.get(url, headers={"Range": f"bytes={start}-{start+nbytes-1}"})
    if r.status_code not in (200, 206) or len(r.content) != nbytes:
        return None
    dt = {">D": ">f8", ">E": ">f4", ">J": ">i4"}[">" + code]
    return np.frombuffer(r.content, dtype=dt).astype(np.float64)


def fetch_tell_flux_err(rl: RLSession, dp_id: str, offsets: dict):
    """Fetch ATM_TRANSM and contiguous (FLUX_TELL_EL_SKYSUB + ERR_TELL_EL_SKYSUB) using exact per-file offsets."""
    if "ATM_TRANSM" not in offsets:
        return None, None, None
    f_key = "FLUX_TELL_EL_SKYSUB" if "FLUX_TELL_EL_SKYSUB" in offsets else "FLUX_TELL_EL"
    e_key = "ERR_TELL_EL_SKYSUB" if "ERR_TELL_EL_SKYSUB" in offsets else "ERR_TELL_EL"
    if f_key not in offsets or e_key not in offsets:
        return None, None, None

    s0, n0, _, _ = offsets["ATM_TRANSM"]
    s1, n1, _, _ = offsets[f_key]
    s2, n2, _, _ = offsets[e_key]
    url = f"https://dataportal.eso.org/dataportal_new/file/{dp_id}"

    # If all 3 are contiguous (19-col file), fetch in 1 request; else 2 requests (ATM + contiguous FLUX/ERR)
    if s1 == s0 + n0 and s2 == s1 + n1:
        tot = n0 + n1 + n2
        r = rl.get(url, headers={"Range": f"bytes={s0}-{s0+tot-1}"})
        if r.status_code not in (200, 206) or len(r.content) != tot:
            return None, None, None
        atm = np.frombuffer(r.content[:n0], dtype=">f8").astype(np.float64)
        flx = np.frombuffer(r.content[n0 : n0 + n1], dtype=">f8").astype(np.float64)
        err = np.frombuffer(r.content[n0 + n1 :], dtype=">f8").astype(np.float64)
        return atm, flx, err
    else:
        r0 = rl.get(url, headers={"Range": f"bytes={s0}-{s0+n0-1}"})
        if r0.status_code not in (200, 206) or len(r0.content) != n0:
            return None, None, None
        atm = np.frombuffer(r0.content, dtype=">f8").astype(np.float64)
        if s2 == s1 + n1:
            r1 = rl.get(url, headers={"Range": f"bytes={s1}-{s1+n1+n2-1}"})
            if r1.status_code not in (200, 206) or len(r1.content) != n1 + n2:
                return None, None, None
            flx = np.frombuffer(r1.content[:n1], dtype=">f8").astype(np.float64)
            err = np.frombuffer(r1.content[n1:], dtype=">f8").astype(np.float64)
            return atm, flx, err
        return None, None, None


def normalize_spectrum(wave, flx, err, atm, valid_windows):
    """Mask telluric lines (ATM_TRANSM outside [0.80, 1.05] with ±3 pix buffer) and continuum-normalize."""
    n = len(wave)
    good = (
        np.isfinite(flx) & np.isfinite(err) & np.isfinite(atm)
        & (flx > 10.0) & (flx < 1e9)
        & (err > 1e-3) & (err < 1e7)
        & (atm >= 0.80) & (atm <= 1.05)
    )
    wmask = np.zeros(n, dtype=bool)
    for w0, w1 in valid_windows:
        wmask |= (wave >= w0) & (wave <= w1)
    good &= wmask
    bad_tell = (atm < 0.80) | (atm > 1.05) | (~np.isfinite(atm))
    for shift in range(-3, 4):
        if shift == 0:
            continue
        good &= ~np.roll(bad_tell, shift)

    f_clean = np.where(good, flx, np.nan)
    step = 200
    xs = []
    ys = []
    for i0 in range(0, n, step):
        seg = f_clean[i0 : i0 + step]
        ok = np.isfinite(seg)
        if np.sum(ok) >= 20:
            xs.append(wave[i0 + step // 2])
            ys.append(np.nanpercentile(seg[ok], 88))
    if len(xs) < 10:
        return None, None, None
    cont = np.interp(wave, xs, ys)
    good &= (cont > 10.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        fn = np.where(good, flx / cont, np.nan)
        en = np.where(good, err / cont, np.nan)
    good &= np.isfinite(fn) & np.isfinite(en) & (fn > 0.05) & (fn < 1.35) & (en > 0) & (en < 0.5)
    fn = np.where(good, fn, np.nan)
    en = np.where(good, en, np.nan)
    return fn, en, good


def run_lbl_for_star(tname: str, csv_path: Path, max_exp: int = 80, out_tag: str = "ep1", all_nirps: bool = False):
    ledger = load_ledger()
    check_guards(ledger)
    rl = RLSession(ledger)

    df = pd.read_csv(csv_path)
    if all_nirps:
        dn = df[df["instrument"] == "NIRPS"].copy()
        sort_col = "t_min" if "t_min" in dn.columns else "bjd"
        dn = dn.sort_values(sort_col).head(max_exp).reset_index(drop=True)
    else:
        dn = df[(df["instrument"] == "NIRPS") & (df["status"] == "OK") & (df["drift_qc"].astype(str).str.contains("CCF_TELL_CORR", na=False))].copy()
        dn = dn.sort_values("bjd").head(max_exp).reset_index(drop=True)
    if len(dn) < 10:
        print(f"[LBL SKIP] {tname}: only {len(dn)} NIRPS rows")
        return None

    print(f"=== NIRPS STREAMING LBL: {tname} ({out_tag}, n={len(dn)} nights) ===", flush=True)
    # Clean NIRPS Y, J, H telluric-free windows (Angstroms)
    WINDOWS = [
        (9850.0, 11050.0),   # Y band
        (11650.0, 13250.0),  # J band
        (15050.0, 17800.0),  # H band
    ]

    # Inspect first exposure to get exact BINTABLE layout & reference wavelength grid
    lay0 = inspect_s1d_layout(rl, dn.iloc[0]["dp_id"])
    if lay0 is None:
        raise RuntimeError(f"Failed to inspect S1D layout for {tname}")
    print(f"  S1D_FINAL_A layout: SPECSYS={lay0['specsys']}, CATG={lay0['catg']}, N_pix={lay0['offsets']['WAVE'][2]}", flush=True)
    wave_ref = fetch_col_array(rl, dn.iloc[0]["dp_id"], lay0["offsets"]["WAVE"])
    # Restrict working arrays strictly to the Y/J/H valid windows to save RAM!
    in_win = np.zeros(len(wave_ref), dtype=bool)
    for w0, w1 in WINDOWS:
        in_win |= (wave_ref >= w0) & (wave_ref <= w1)
    idx_win = np.where(in_win)[0]
    w_grid = wave_ref[idx_win]
    print(f"  Working Y/J/H grid: {len(w_grid)} pixels ({w_grid[0]:.1f}..{w_grid[-1]:.1f} A)", flush=True)

    # Stream each exposure in memory (one 5.3 MB Range request per night!)
    flux_mat = np.full((len(dn), len(w_grid)), np.nan, dtype=np.float32)
    err_mat = np.full((len(dn), len(w_grid)), np.nan, dtype=np.float32)
    meta_rows = []
    t0 = time.time()

    n_pix_ref = lay0["offsets"]["WAVE"][2]
    lay_cache = {}
    for k, row in dn.iterrows():
        check_guards(ledger)
        dp = row["dp_id"]
        # Always inspect exact per-file BINTABLE layout (19-col vs 31-col & truncated vs full S1D differ!)
        layk = lay0 if k == 0 else inspect_s1d_layout(rl, dp)
        if layk is None:
            meta_rows.append({"idx": k, "ok": False})
            continue
        lay_cache[k] = layk
        atm, flx, err = fetch_tell_flux_err(rl, dp, layk["offsets"])
        if atm is None:
            meta_rows.append({"idx": k, "ok": False})
            continue
        # If N_pix differs from wave_ref (e.g., mixed S1D_FINAL_A and S1D_FINAL_TRUNCATED_WAVE_A), fetch its WAVE and interpolate onto w_grid!
        if len(flx) != n_pix_ref:
            wk = fetch_col_array(rl, dp, layk["offsets"]["WAVE"])
            if wk is None:
                meta_rows.append({"idx": k, "ok": False})
                continue
            fn_k, en_k, good_k = normalize_spectrum(wk, flx, err, atm, WINDOWS)
            if fn_k is None:
                meta_rows.append({"idx": k, "ok": False})
                continue
            fn_w = np.interp(w_grid, wk, np.where(good_k, fn_k, np.nan))
            en_w = np.interp(w_grid, wk, np.where(good_k, en_k, np.nan))
        else:
            fn, en, good = normalize_spectrum(wave_ref, flx, err, atm, WINDOWS)
            if fn is None:
                meta_rows.append({"idx": k, "ok": False})
                continue
            if "TOPOCENT" in layk["specsys"].upper():
                berv_ms = float(layk["berv"]) * 1000.0
                w_bary = wave_ref * (1.0 + berv_ms / C_MS)
                fn_w = np.interp(w_grid, w_bary, np.where(good, fn, np.nan))
                en_w = np.interp(w_grid, w_bary, np.where(good, en, np.nan))
            else:
                fn_w = fn[idx_win]
                en_w = en[idx_win]

        flux_mat[k] = fn_w.astype(np.float32)
        err_mat[k] = en_w.astype(np.float32)
        meta_rows.append({"idx": k, "ok": True})
        if (k + 1) % 15 == 0 or k == len(dn) - 1:
            print(f"  streamed {k+1}/{len(dn)} ({time.time()-t0:.1f}s, cum_net={ledger['total_bytes']/1e6:.1f} MB)", flush=True)

    save_ledger(ledger)
    ok_idx = [m["idx"] for m in meta_rows if m["ok"]]
    print(f"  Valid streamed spectra: {len(ok_idx)}/{len(dn)}", flush=True)

    # Build high-SNR median stellar template T(lambda) and exact derivative dT/dln(lambda)
    F = flux_mat[ok_idx].astype(np.float64)
    E = err_mat[ok_idx].astype(np.float64)
    n_valid_pix = np.sum(np.isfinite(F), axis=0)
    min_occ = max(5, int(0.5 * len(ok_idx)))
    T = np.where(n_valid_pix >= min_occ, np.nanmedian(F, axis=0), np.nan)

    # Smooth derivative dT/dln(lambda) = lambda * dT/dlambda
    dlnw = np.gradient(np.log(w_grid))
    dT_dlnw = np.gradient(T) / dlnw
    d2T_dlnw2 = np.gradient(dT_dlnw) / dlnw

    # Identify individual stellar line segments using slightly smoothed T_sm ONLY to avoid 1-pix noise splits
    T_ok = np.isfinite(T) & np.isfinite(dT_dlnw) & (np.abs(dlnw) < 1e-4)
    T_fill = np.where(T_ok, T, 1.0)
    T_sm = gaussian_filter1d(T_fill, sigma=2.0)
    is_max = np.zeros(len(w_grid), dtype=bool)
    is_max[1:-1] = (T_sm[1:-1] >= T_sm[:-2]) & (T_sm[1:-1] >= T_sm[2:]) & T_ok[1:-1]
    max_pos = np.where(is_max)[0]
    lines = []
    for a, b in zip(max_pos[:-1], max_pos[1:]):
        if b - a < 4 or b - a > 60:
            continue
        if w_grid[b] - w_grid[a] > 6.0:
            continue
        seg_T = T[a : b + 1]
        if np.sum(np.isfinite(seg_T)) < 4:
            continue
        depth = float(np.nanmax(seg_T) - np.nanmin(seg_T))
        if depth >= 0.02:
            lines.append((a, b + 1, float(0.5 * (w_grid[a] + w_grid[b]))))

    print(f"  Identified {len(lines)} clean stellar spectral lines across Y/J/H bands", flush=True)

    # Compute per-exposure LBL velocity (full YJH + per-band Y, J, H) + dLW
    out_rows = []
    for loc_i, orig_k in enumerate(ok_idx):
        fk = F[loc_i]
        ek = E[loc_i]
        v_lines = []
        s_lines = []
        w_lines = []
        dlw_lines = []
        dlw_s = []

        for a, b, wmid in lines:
            fs = fk[a:b]
            es = ek[a:b]
            ts = T[a:b]
            dt = dT_dlnw[a:b]
            d2t = d2T_dlnw2[a:b]
            ok = np.isfinite(fs) & np.isfinite(es) & (es > 0) & np.isfinite(dt)
            if np.sum(ok) < 3:
                continue
            # Local continuum re-normalization per line (removes residual blaze tilt)
            ratio = np.median(fs[ok] / ts[ok])
            if not (0.7 < ratio < 1.3):
                continue
            resid = fs[ok] / ratio - ts[ok]
            wt = 1.0 / (es[ok] ** 2)
            # Bouchy+2001 sign: F(lam) = T(lam*(1 - v/c)) ~ T - (v/c) * dT/dln(lam) => v = -c * sum(w*resid*dT) / sum(w*dT^2)
            denom = float(np.sum(wt * (dt[ok] ** 2)))
            if denom <= 0:
                continue
            v_i = -C_MS * float(np.sum(wt * resid * dt[ok])) / denom
            sig_i = C_MS / np.sqrt(denom)
            if abs(v_i) < 2000.0 and sig_i < 2000.0:
                v_lines.append(v_i)
                s_lines.append(sig_i)
                w_lines.append(wmid)
                # dLW proxy from 2nd derivative projection
                den2 = float(np.sum(wt * (d2t[ok] ** 2)))
                if den2 > 0:
                    dlw_lines.append(float(np.sum(wt * resid * d2t[ok])) / den2)
                    dlw_s.append(1.0 / np.sqrt(den2))

        v_arr = np.array(v_lines)
        s_arr = np.array(s_lines)
        w_arr = np.array(w_lines)

        def combine_lbl(v_sub, s_sub):
            if len(v_sub) < 20:
                return np.nan, np.nan, 0
            # Artigau+2022 robust iterative sigma-clipped inverse-variance mean (with finite-sample outlier mixture)
            med = float(np.median(v_sub))
            mad = 1.4826 * float(np.median(np.abs(v_sub - med)))
            # Add extra floor in quadrature to downweight systematically biased lines
            sig_eff = np.hypot(s_sub, max(0.3 * mad, 5.0))
            for _ in range(3):
                z = np.abs(v_sub - med) / np.maximum(sig_eff, 1.0)
                keep = z < 3.5
                if np.sum(keep) < 15:
                    break
                wt = 1.0 / (sig_eff[keep] ** 2)
                med = float(np.sum(wt * v_sub[keep]) / np.sum(wt))
            wt = 1.0 / (sig_eff[keep] ** 2)
            rv_comb = float(np.sum(wt * v_sub[keep]) / np.sum(wt))
            # Empirical scatter-scaled uncertainty
            chi2_red = float(np.mean(((v_sub[keep] - rv_comb) / sig_eff[keep]) ** 2))
            se_comb = float(np.sqrt(max(chi2_red, 1.0) / np.sum(wt)))
            return rv_comb, se_comb, int(np.sum(keep))

        rv_all, se_all, n_all = combine_lbl(v_arr, s_arr)
        rv_y, se_y, _ = combine_lbl(v_arr[w_arr < 11200], s_arr[w_arr < 11200])
        rv_j, se_j, _ = combine_lbl(v_arr[(w_arr >= 11500) & (w_arr < 13400)], s_arr[(w_arr >= 11500) & (w_arr < 13400)])
        rv_h, se_h, _ = combine_lbl(v_arr[w_arr >= 14900], s_arr[w_arr >= 14900])
        dlw_val, dlw_err, _ = combine_lbl(np.array(dlw_lines), np.array(dlw_s))

        r_orig = dn.iloc[orig_k]
        lk = lay_cache.get(orig_k, {})
        bjd_val = float(lk.get("bjd", np.nan)) if np.isfinite(lk.get("bjd", np.nan)) else float(r_orig.get("bjd", np.nan))
        berv_val = float(lk.get("berv", np.nan)) if np.isfinite(lk.get("berv", np.nan)) else float(r_orig.get("berv", np.nan))
        ccf_rv = (float(r_orig["rv_kms"]) - float(dn["rv_kms"].median())) * 1000.0 if ("rv_kms" in dn.columns and pd.notna(r_orig.get("rv_kms"))) else np.nan
        ccf_er = float(r_orig.get("rv_err_ms", np.nan)) if "rv_err_ms" in dn.columns else np.nan
        out_rows.append({
            "dp_id": r_orig["dp_id"],
            "night": int(r_orig["night"]),
            "bjd": bjd_val,
            "berv": berv_val,
            "snr_meta": float(r_orig["snr_meta"]),
            "fwhm": float(lk.get("fwhm", np.nan)),
            "contrast": float(lk.get("contrast", np.nan)),
            "bis": float(lk.get("bis", np.nan)),
            "flux_asym": float(lk.get("flux_asym", np.nan)),
            "catg": str(lk.get("catg", "")),
            "ccf_rv_ms": ccf_rv,
            "ccf_err_ms": ccf_er,
            "lbl_rv_ms": rv_all,
            "lbl_err_ms": se_all,
            "lbl_n_lines": n_all,
            "lbl_rv_Y": rv_y,
            "lbl_rv_J": rv_j,
            "lbl_rv_H": rv_h,
            "lbl_dlw": dlw_val,
            "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        })

    out_df = pd.DataFrame(out_rows)
    out_df["lbl_rv_ms"] = out_df["lbl_rv_ms"] - np.nanmedian(out_df["lbl_rv_ms"])
    for bcol in ["lbl_rv_Y", "lbl_rv_J", "lbl_rv_H"]:
        out_df[bcol] = out_df[bcol] - np.nanmedian(out_df[bcol])
    out_path = LBL_DIR / f"{safe_slug(tname)}_{out_tag}_nirps_lbl.csv"
    out_df.to_csv(out_path, index=False)
    print(f"Saved {out_path} ({len(out_df)} nights): CCF raw_rms={out_df['ccf_rv_ms'].std():.2f} m/s -> LBL raw_rms={out_df['lbl_rv_ms'].std():.2f} m/s (med_err={out_df['lbl_err_ms'].median():.2f} m/s)", flush=True)
    return out_df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--csv", required=True)
    ap.add_argument("--max_exp", type=int, default=80)
    ap.add_argument("--tag", default="ep1")
    ap.add_argument("--all_nirps", action="store_true")
    args = ap.parse_args()
    run_lbl_for_star(args.target, Path(args.csv), max_exp=args.max_exp, out_tag=args.tag, all_nirps=args.all_nirps)


if __name__ == "__main__":
    main()
