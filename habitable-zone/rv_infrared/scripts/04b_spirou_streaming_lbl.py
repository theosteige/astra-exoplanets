#!/usr/bin/env python3
"""Step 4b: True Streaming In-Memory Line-by-Line (LBL / Artigau+2022 / Bouchy+2001)
RV Extractor on Public CADC CFHT/SPIRou APERO 0.7.295 `t.fits` (telluric-corrected e2ds).
- Streams `t.fits` (18.4 MB) directly into RAM with max 2 download workers; ZERO FITS saved to disk!
- Uses APERO's `FluxAB`, `WaveAB`, and `Recon` telluric transmission model.
- Merges simultaneous Fabry-Perot drift (`RV_DRIFT`) from already-extracted `v.fits` headers by odometer.
- Computes:
  1) Per-line Bouchy+2001 velocities (~3,000-6,000 lines across clean Y/J/H/K orders)
  2) Iterative Huber / sigma-clipped inverse-variance LBL mean RV + formal error
  3) Band-by-band chromatic LBL RVs (YJ, H, K)
  4) Artigau+2022 `d2v` (line-width / dTemp proxy) from second derivative of template!
First validates on positive control `Gl15A` (GJ 15 A b, 11.44 d, K=1.68 m/s), then runs on
primary target `GJ4333` (LP 462-27, 23.4705 d, K_pred=1.53 m/s) as triggered by sealed rule (se_K > 0.55 m/s)."""
import concurrent.futures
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
from scipy.ndimage import median_filter

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA_H = ROOT / "data" / "prong1_spirou_headers"
DATA_LBL = ROOT / "data" / "spirou_lbl"
REPORTS = ROOT / "reports"
LOGS = ROOT / "logs"
DATA_LBL.mkdir(parents=True, exist_ok=True)

CADC_RAVEN = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/"
C_MS = 299792458.0
C_KMS = 299792.458

# Clean SPIRou echelle orders (avoiding the saturated H2O telluric gaps between Y/J, J/H, H/K)
# SPIRou 49 orders: 0..48 span ~960 nm to ~2500 nm.
# Band splits: YJ (orders 1..17), H (orders 21..34), K (orders 38..47)
CLEAN_ORDERS = list(range(2, 16)) + list(range(22, 34)) + list(range(39, 47))
ORDER_BAND = {}
for o in range(2, 16):
    ORDER_BAND[o] = "YJ"
for o in range(22, 34):
    ORDER_BAND[o] = "H"
for o in range(39, 47):
    ORDER_BAND[o] = "K"


def fetch_tfits_arrays(v_uri: str, session: requests.Session) -> dict:
    """Stream one t.fits (replacing trailing v.fits -> t.fits) in memory; extract only CLEAN_ORDERS."""
    t_uri = re.sub(r"v\.fits$", "t.fits", v_uri)
    url = CADC_RAVEN + t_uri
    for attempt in range(2):
        try:
            r = session.get(url, timeout=45)
            if r.status_code != 200:
                if attempt == 0 and r.status_code >= 500:
                    time.sleep(0.5)
                    continue
                return {"v_uri": v_uri, "t_uri": t_uri, "ok": False, "err": f"http_{r.status_code}"}
            with fits.open(io.BytesIO(r.content), memmap=False) as hdul:
                h1 = hdul[1].header
                bjd = float(h1.get("BJD", np.nan))
                berv = float(h1.get("BERV", np.nan))
                ver = str(h1.get("VERSION", ""))
                flux = np.asarray(hdul[1].data[CLEAN_ORDERS, :], dtype=np.float32)
                wave = np.asarray(hdul[2].data[CLEAN_ORDERS, :], dtype=np.float64)
                recon = np.asarray(hdul[4].data[CLEAN_ORDERS, :], dtype=np.float32)
            return {
                "v_uri": v_uri, "t_uri": t_uri, "ok": True,
                "bjd": bjd, "berv": berv, "version": ver,
                "flux": flux, "wave": wave, "recon": recon,
            }
        except Exception as e:
            if attempt == 0:
                time.sleep(0.5)
                continue
            return {"v_uri": v_uri, "t_uri": t_uri, "ok": False, "err": str(e)[:80]}
    return {"v_uri": v_uri, "t_uri": t_uri, "ok": False, "err": "failed"}


def norm_order_flux(f: np.ndarray, recon: np.ndarray, recon_min: float = 0.65) -> tuple[np.ndarray, np.ndarray]:
    """Normalize a 1D order spectrum by low-order median continuum and mask tellurics/edges."""
    good = np.isfinite(f) & (f > 0) & np.isfinite(recon) & (recon >= recon_min)
    good[:80] = False
    good[-80:] = False
    if good.sum() < 400:
        return np.full_like(f, np.nan, dtype=np.float64), np.zeros(len(f), dtype=bool)
    # Estimate smooth continuum using 90th percentile in 128-pix blocks interpolated
    n = len(f)
    bx, by = [], []
    for i0 in range(80, n - 80, 128):
        sl = slice(i0, min(i0 + 128, n - 80))
        gm = good[sl]
        if gm.sum() >= 20:
            bx.append(0.5 * (i0 + min(i0 + 128, n - 80)))
            by.append(float(np.percentile(f[sl][gm], 90)))
    if len(bx) < 4:
        return np.full_like(f, np.nan, dtype=np.float64), np.zeros(len(f), dtype=bool)
    cont = np.interp(np.arange(n, dtype=np.float64), bx, by)
    cont = np.maximum(cont, 1e-6)
    fn = f.astype(np.float64) / cont
    good &= np.isfinite(fn) & (fn > 0.05) & (fn < 1.35)
    return fn, good


def build_template_and_lines(sample_uris: list[str]) -> dict:
    """Pass 1: Stream ~24 high-SNR nights across BERV phases, build rest-frame median template & line list."""
    print(f"  [LBL Pass 1] Streaming {len(sample_uris)} t.fits across BERV cycle for stellar template...", flush=True)
    sess = requests.Session()
    specs = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(fetch_tfits_arrays, u, sess) for u in sample_uris]
        for f in concurrent.futures.as_completed(futs):
            res = f.result()
            if res["ok"] and np.isfinite(res["berv"]):
                specs.append(res)
    print(f"  [LBL Pass 1] Loaded {len(specs)}/{len(sample_uris)} t.fits into memory.", flush=True)
    assert len(specs) >= 8, "Too few valid t.fits for template!"

    n_ord = len(CLEAN_ORDERS)
    # Common rest-frame log-wavelength grid per order (from first spectrum)
    ref = specs[0]
    beta0 = ref["berv"] / C_KMS
    dop0 = np.sqrt((1.0 + beta0) / (1.0 - beta0))

    grids = []
    templates = []
    d1_list = []
    d2_list = []
    line_segments = []  # list of (ord_idx, band, i_start, i_end)

    for oi in range(n_ord):
        w_ref = ref["wave"][oi] * dop0
        ok_w = np.isfinite(w_ref) & (w_ref > 500.0)
        if ok_w.sum() < 1000:
            grids.append(None); templates.append(None); d1_list.append(None); d2_list.append(None)
            continue
        wmin, wmax = float(np.nanpercentile(w_ref[ok_w], 2)), float(np.nanpercentile(w_ref[ok_w], 98))
        # Uniform grid in ln(lambda) -> constant dv per pixel!
        lnw = np.linspace(np.log(wmin), np.log(wmax), 3800)
        dv_pix = C_MS * (lnw[1] - lnw[0])  # m/s per pixel (~2200 m/s)
        stack = np.full((len(specs), len(lnw)), np.nan, dtype=np.float64)
        for si, sp in enumerate(specs):
            beta = sp["berv"] / C_KMS
            dop = np.sqrt((1.0 + beta) / (1.0 - beta))
            w_bary = sp["wave"][oi] * dop
            fn, good = norm_order_flux(sp["flux"][oi], sp["recon"][oi], recon_min=0.70)
            m = good & np.isfinite(w_bary) & (w_bary > 500.0)
            if m.sum() < 500:
                continue
            # Ensure monotonic wavelength
            order_s = np.argsort(w_bary[m])
            x_in = np.log(w_bary[m][order_s])
            y_in = fn[m][order_s]
            # Mask gaps > 4 pixels in input to avoid linear interpolation across masked telluric holes
            y_interp = np.interp(lnw, x_in, y_in, left=np.nan, right=np.nan)
            # Check nearest valid pixel distance
            idx_hi = np.clip(np.searchsorted(x_in, lnw), 0, len(x_in) - 1)
            idx_lo = np.clip(idx_hi - 1, 0, len(x_in) - 1)
            d_near = np.minimum(np.abs(lnw - x_in[idx_hi]), np.abs(lnw - x_in[idx_lo]))
            y_interp[d_near > 2.5 * (lnw[1] - lnw[0])] = np.nan
            stack[si] = y_interp

        n_valid = np.sum(np.isfinite(stack), axis=0)
        tmpl = np.where(n_valid >= max(5, len(specs) // 3), np.nanmedian(stack, axis=0), np.nan)
        # Derivatives wrt velocity v (if star moves at +dv, spectrum shifts to LONGER wavelength:
        # F_obs(lnw) = T(lnw - dv/c) ≈ T(lnw) - (dT/dlnw)*(dv/c) = T(lnw) - (dT/dv)*dv
        # Wait: let's define dT_dv = - (1/c) * dT/dlnw so that F_obs - T ≈ + dT_dv * dv!
        # Let's verify sign: if star recedes (+dv > 0), absorption line shifts red (+dlnw = +dv/c).
        # At the red wing of an absorption line (where dT/dlnw > 0), F_obs < T (flux drops!), so F_obs - T < 0.
        # Thus F_obs - T = -(dT/dlnw) * (dv/c) = dT_dv * dv with dT_dv = -(1/c)*dT/dlnw!
        dT_dlnw = np.gradient(tmpl, lnw[1] - lnw[0])
        dT_dv = -dT_dlnw / C_MS  # units: flux / (m/s)
        d2T_dv2 = np.gradient(dT_dv, dv_pix)  # units: flux / (m/s)^2

        grids.append(lnw)
        templates.append(tmpl)
        d1_list.append(dT_dv)
        d2_list.append(d2T_dv2)

        # Segment into individual stellar absorption lines (local maxima bounding a dip of depth >= 3%)
        # Find local maxima where tmpl is finite
        fin = np.isfinite(tmpl) & np.isfinite(dT_dv)
        maxima = []
        for k in range(2, len(tmpl) - 2):
            if fin[k - 1] and fin[k] and fin[k + 1] and tmpl[k] >= tmpl[k - 1] and tmpl[k] >= tmpl[k + 1]:
                maxima.append(k)
        band = ORDER_BAND[CLEAN_ORDERS[oi]]
        for a, b in zip(maxima[:-1], maxima[1:]):
            if 4 <= (b - a) <= 45:
                seg = tmpl[a:b + 1]
                if np.all(np.isfinite(seg)) and (np.max(seg) - np.min(seg)) >= 0.03:
                    line_segments.append((oi, band, a, b + 1))

    # Free specs immediately!
    del specs
    print(f"  [LBL Pass 1] Built template across {n_ord} orders with {len(line_segments)} clean stellar lines!", flush=True)
    return {"grids": grids, "templates": templates, "d1": d1_list, "d2": d2_list, "lines": line_segments}


def robust_lbl_combine(v_arr: np.ndarray, e_arr: np.ndarray) -> tuple[float, float, int]:
    """Artigau+2022 style iterative sigma-clipped inverse-variance weighted mean of per-line velocities."""
    m = np.isfinite(v_arr) & np.isfinite(e_arr) & (e_arr > 0) & (np.abs(v_arr) < 1500.0)
    if m.sum() < 50:
        return np.nan, np.nan, int(m.sum())
    v = v_arr[m]
    e = e_arr[m]
    # Initial robust center
    v0 = float(np.median(v))
    for _ in range(5):
        # Estimate extra per-line dispersion via normalized residuals
        resid = v - v0
        sig_scale = max(1.0, 1.4826 * float(np.median(np.abs(resid / e))))
        eff_e = e * sig_scale
        # Soft Huber/Chauvenet clipping at 3.5 sigma
        inlier = np.abs(resid) <= 3.5 * eff_e
        if inlier.sum() < 50:
            break
        w = 1.0 / (eff_e[inlier] ** 2)
        v0 = float(np.sum(w * v[inlier]) / np.sum(w))
    inlier = np.abs(v - v0) <= 3.5 * eff_e
    w = 1.0 / (eff_e[inlier] ** 2)
    v_fin = float(np.sum(w * v[inlier]) / np.sum(w))
    # Empirical formal error from weighted variance of lines
    e_fin = float(1.0 / np.sqrt(np.sum(w)))
    return v_fin, e_fin, int(inlier.sum())


def extract_one_lbl(v_uri: str, tmpl_pack: dict, session: requests.Session) -> dict:
    """Stream one t.fits, compute per-line Bouchy+2001 LBL velocity + YJ/H/K chromatic + d2v, discard spectrum."""
    sp = fetch_tfits_arrays(v_uri, session)
    if not sp["ok"] or not np.isfinite(sp["berv"]):
        return {"v_uri": v_uri, "ok": False, "err": sp.get("err", "nan_berv")}

    beta = sp["berv"] / C_KMS
    dop = np.sqrt((1.0 + beta) / (1.0 - beta))

    # Interpolate each order onto template grid once
    ord_f = []
    ord_snr = []
    for oi in range(len(CLEAN_ORDERS)):
        lnw = tmpl_pack["grids"][oi]
        if lnw is None:
            ord_f.append(None); ord_snr.append(1.0)
            continue
        w_bary = sp["wave"][oi] * dop
        fn, good = norm_order_flux(sp["flux"][oi], sp["recon"][oi], recon_min=0.65)
        m = good & np.isfinite(w_bary) & (w_bary > 500.0)
        if m.sum() < 500:
            ord_f.append(None); ord_snr.append(1.0)
            continue
        order_s = np.argsort(w_bary[m])
        x_in = np.log(w_bary[m][order_s])
        y_in = fn[m][order_s]
        y_int = np.interp(lnw, x_in, y_in, left=np.nan, right=np.nan)
        idx_hi = np.clip(np.searchsorted(x_in, lnw), 0, len(x_in) - 1)
        idx_lo = np.clip(idx_hi - 1, 0, len(x_in) - 1)
        d_near = np.minimum(np.abs(lnw - x_in[idx_hi]), np.abs(lnw - x_in[idx_lo]))
        y_int[d_near > 2.5 * (lnw[1] - lnw[0])] = np.nan
        # Re-scale order median slightly to match template (removes tiny continuum tilt)
        tmpl = tmpl_pack["templates"][oi]
        mm = np.isfinite(y_int) & np.isfinite(tmpl) & (tmpl > 0.5)
        if mm.sum() < 300:
            ord_f.append(None); ord_snr.append(1.0)
            continue
        ratio = np.median(y_int[mm] / tmpl[mm])
        y_int = y_int / max(ratio, 0.2)
        # Empirical pixel noise from robust residual vs template
        resid_ord = y_int[mm] - tmpl[mm]
        pix_sig = max(1.4826 * float(np.median(np.abs(resid_ord))), 0.003)
        ord_f.append(y_int)
        ord_snr.append(pix_sig)

    # Compute per-line velocities & d2v across all segmented lines
    lines = tmpl_pack["lines"]
    n_l = len(lines)
    v_l = np.full(n_l, np.nan, dtype=np.float64)
    e_l = np.full(n_l, np.nan, dtype=np.float64)
    d2_l = np.full(n_l, np.nan, dtype=np.float64)
    ed2_l = np.full(n_l, np.nan, dtype=np.float64)
    bands = []

    for idx, (oi, band, a, b) in enumerate(lines):
        bands.append(band)
        yi = ord_f[oi]
        if yi is None:
            continue
        f_seg = yi[a:b]
        if not np.all(np.isfinite(f_seg)):
            continue
        t_seg = tmpl_pack["templates"][oi][a:b]
        d1_seg = tmpl_pack["d1"][oi][a:b]
        d2_seg = tmpl_pack["d2"][oi][a:b]
        psig = ord_snr[oi]
        # Local linear continuum adjustment per line (zero-order offset removed via mean residual or pure flux match)
        df = f_seg - t_seg
        # Reject cosmic rays / unmasked telluric spikes inside line
        if np.max(np.abs(df)) > 0.25:
            continue
        w = 1.0 / (psig ** 2)
        denom = float(np.sum(w * d1_seg * d1_seg))
        if denom <= 1e-12:
            continue
        v_line = float(np.sum(w * df * d1_seg) / denom)
        e_line = float(1.0 / np.sqrt(denom))
        v_l[idx] = v_line
        e_l[idx] = e_line
        # Second-derivative projection (d2v ~ delta(FWHM^2) proxy!) after subtracting v_line * d1
        df2 = df - v_line * d1_seg
        denom2 = float(np.sum(w * d2_seg * d2_seg))
        if denom2 > 1e-24:
            d2_l[idx] = float(np.sum(w * df2 * d2_seg) / denom2)
            ed2_l[idx] = float(1.0 / np.sqrt(denom2))

    bands = np.asarray(bands)
    v_all, e_all, n_used = robust_lbl_combine(v_l, e_l)
    v_yj, e_yj, n_yj = robust_lbl_combine(v_l[bands == "YJ"], e_l[bands == "YJ"])
    v_h, e_h, n_h = robust_lbl_combine(v_l[bands == "H"], e_l[bands == "H"])
    v_k, e_k, n_k = robust_lbl_combine(v_l[bands == "K"], e_l[bands == "K"])
    # d2v robust median
    m2 = np.isfinite(d2_l) & np.isfinite(ed2_l) & (ed2_l > 0)
    d2v_med = float(np.median(d2_l[m2])) if m2.sum() > 50 else np.nan

    return {
        "v_uri": v_uri, "t_uri": sp["t_uri"], "ok": True,
        "bjd": sp["bjd"], "berv": sp["berv"], "version": sp["version"],
        "lbl_rv_ms": v_all, "lbl_err_ms": e_all, "n_lines": n_used,
        "lbl_yj_ms": v_yj, "lbl_yj_err": e_yj,
        "lbl_h_ms": v_h, "lbl_h_err": e_h,
        "lbl_k_ms": v_k, "lbl_k_err": e_k,
        "d2v": d2v_med,
    }


def run_target_lbl(target_tag: str, hdr_csv: Path, expected_obj: str, max_nights: int = 250) -> pd.DataFrame:
    out_csv = DATA_LBL / f"{target_tag}_spirou_lbl.csv"
    if out_csv.exists():
        print(f"Loaded cached LBL {out_csv}", flush=True)
        return pd.read_csv(out_csv)

    hdr = pd.read_csv(hdr_csv)
    hdr = hdr[(hdr["version"].astype(str) == "0.7.295")].copy()
    exp_norm = re.sub(r"[\s_\-]+", "", expected_obj.upper()).replace("GL", "GJ")
    hdr = hdr[hdr["drsobjn"].astype(str).apply(lambda s: re.sub(r"[\s_\-]+", "", s.upper()).replace("GL", "GJ")) == exp_norm].copy()
    hdr = hdr.dropna(subset=["bjd", "uri"]).sort_values("bjd").reset_index(drop=True)
    hdr["night"] = np.floor(hdr["bjd"] - 2400000.0).astype(np.int64)

    # Pick the single highest-SNR exposure per night (streams 1x 18.4 MB t.fits/night; 0 FITS kept on disk!)
    nightly = hdr.sort_values("spemsnr", ascending=False).groupby("night", as_index=False).first().sort_values("bjd").reset_index(drop=True)
    if len(nightly) > max_nights:
        nightly = nightly.iloc[:max_nights].reset_index(drop=True)

    print(f"\n=== STREAMING LBL FOR {target_tag} ({len(nightly)} unique APERO 0.7.295 nights) ===", flush=True)
    # Pass 1: select 24 high-SNR nights evenly spread across BERV quantiles!
    top_snr = nightly.sort_values("spemsnr", ascending=False).head(min(80, len(nightly))).sort_values("berv")
    pick_idx = np.linspace(0, len(top_snr) - 1, min(24, len(top_snr)), dtype=int)
    tmpl_uris = top_snr.iloc[pick_idx]["uri"].tolist()

    t0 = time.time()
    tmpl_pack = build_template_and_lines(tmpl_uris)

    # Pass 2: stream all nightly t.fits with max 2 workers!
    uris = nightly["uri"].tolist()
    print(f"  [LBL Pass 2] Streaming {len(uris)} nightly t.fits (max 2 workers, 0 FITS saved)...", flush=True)
    sess = requests.Session()
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(extract_one_lbl, u, tmpl_pack, sess) for u in uris]
        done_n = 0
        for f in concurrent.futures.as_completed(futs):
            rows.append(f.result())
            done_n += 1
            if done_n % 40 == 0 or done_n == len(uris):
                print(f"    -> {target_tag} LBL progress: {done_n}/{len(uris)} ({time.time()-t0:.0f}s)", flush=True)

    res_df = pd.DataFrame(rows)
    res_df = res_df[res_df["ok"]].copy()
    # Merge simultaneous FP drift (RV_DRIFT) & telemetry from v.fits headers by exact URI!
    merged = res_df.merge(
        nightly[["uri", "rv_drift_kms", "wfpdrift_kms", "mkt_arv_ms", "mkt_aerv_ms", "ccf_fwhm", "ccf_bis", "ccf_cont", "tlpeh2o", "airmass", "spemsnr"]],
        left_on="v_uri", right_on="uri", how="left",
    ).sort_values("bjd").reset_index(drop=True)
    merged.to_csv(out_csv, index=False)
    print(f"  Saved {out_csv} ({len(merged)} nights in {time.time()-t0:.1f}s)", flush=True)
    return merged


def evaluate_lbl_against_sealed(target_tag: str, df_lbl: pd.DataFrame, pred: dict):
    import sys
    sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
    sys.path.insert(0, str(ROOT / "scripts"))
    import rv_engine as rve
    from importlib import import_module
    m4 = import_module("04_test_prong1_lp462_spirou")

    print(f"\n--- LBL EVALUATION: {target_tag} | P={pred['period_pred_d']:.4f} d, K_pred={pred['K_pred_ms']:.2f} m/s ---", flush=True)
    out = {}
    for drift_label, sign in [("LBL_minus_RVDRIFT", -1.0), ("LBL_plus_RVDRIFT", +1.0), ("LBL_RAW", 0.0)]:
        sub = df_lbl.dropna(subset=["bjd", "lbl_rv_ms", "lbl_err_ms"]).copy()
        rv = sub["lbl_rv_ms"].to_numpy() + sign * sub["rv_drift_kms"].fillna(0.0).to_numpy() * 1000.0
        med = float(np.median(rv))
        mad = 1.4826 * float(np.median(np.abs(rv - med)))
        keep = np.abs(rv - med) <= max(5.0 * mad, 30.0)
        sub = sub[keep].reset_index(drop=True)
        rv = rv[keep] - float(np.median(rv[keep]))
        err = sub["lbl_err_ms"].clip(lower=0.5, upper=15.0).to_numpy()
        dt = np.diff(sub["bjd"].to_numpy())
        p2p = 1.4826 * float(np.median(np.abs(np.diff(rv)[dt <= 3.0]))) / np.sqrt(2.0) if (dt <= 3.0).sum() >= 5 else np.nan
        d_ev = pd.DataFrame({
            "bjd": sub["bjd"].to_numpy(), "rv": rv, "err": err, "group": "SPIROU_LBL",
            "berv": sub["berv"].to_numpy(), "ccf_fwhm": sub["ccf_fwhm"].to_numpy(),
            "ccf_bis": sub["ccf_bis"].to_numpy(), "ccf_cont": sub["ccf_cont"].to_numpy(),
            "tlpeh2o": sub["tlpeh2o"].to_numpy(), "d2v": sub["d2v"].to_numpy(),
        })
        ev = rve.eval_holdout_prediction(d_ev, pred, run_sign_controls=True, run_gp_check=False)
        gp = m4.eval_gp_fixed_phase(d_ev, pred)
        out[drift_label] = {"n": int(len(d_ev)), "rms": round(float(np.std(rv)), 2), "mad": round(float(1.4826*np.median(np.abs(rv))), 2), "p2p": round(float(p2p), 2), "white": ev, "gp": gp}
        print(
            f"  [{drift_label:18s}] n={len(d_ev):3d} RMS={np.std(rv):5.2f} MAD={1.4826*np.median(np.abs(rv)):5.2f} p2p={p2p:4.2f} "
            f"| W: K={ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:.2f} z={ev['z_fixed']:+5.2f} (p={ev['p_fixed_1sided']:.5f}) dL_pr={ev['dlnl_prior_marg']:+5.2f} "
            f"| GP: K={gp['K_gp_fix_ms']:+5.2f}+/-{gp['se_K_gp_ms']:.2f} z={gp['z_gp_fix']:+5.2f} dL={gp['dlnl_gp_fixed']:+5.2f} sj={gp['gp_sj_ms']:.2f} | quad={ev['ctrl_z_quad90']:+5.2f}",
            flush=True,
        )
    return out


def main():
    # Verify seal first!
    import hashlib
    p_path = ROOT / "predictions/frozen_predictions_prong1_lp462_spirou.json"
    s_path = ROOT / "predictions/seal_prong1_lp462_spirou.json"
    sha = hashlib.sha256(p_path.read_bytes()).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], "SEAL MISMATCH!"
    payload = json.loads(p_path.read_text())
    print(f"SEAL VERIFIED OK: {sha} | LBL post-seal UTC: {datetime.now(timezone.utc).isoformat()}", flush=True)

    results = {}
    # 1. Validate LBL on calibration positive control Gl15A FIRST!
    gl15a_csv = DATA_H / "Gl15A_vfits_headers.csv"
    if not gl15a_csv.exists():
        gl15a_csv = ROOT / "data/posctrl_gl15a_spirou_vfits_headers.csv"
    pred_gl15a = [p for p in payload["predictions"] if p["spirou_target_name"] == "Gl15A"][0]
    df_gl15a = run_target_lbl("Gl15A", gl15a_csv, "Gl15A")
    results["Gl15A_GJ15Ab"] = evaluate_lbl_against_sealed("Gl15A", df_gl15a, pred_gl15a)

    # 2. Run EXACT SAME LBL pipeline on primary target LP 462-27 (GJ 4333) — 181 nights!
    gj4333_csv = DATA_H / "GJ4333_vfits_headers.csv"
    df_gj4333 = run_target_lbl("GJ4333", gj4333_csv, "GJ4333")
    for p in payload["predictions"]:
        if p["spirou_target_name"] == "GJ4333":
            results[f"GJ4333_{p['tier']}"] = evaluate_lbl_against_sealed(f"GJ4333_{p['tier']}", df_gj4333, p)

    (REPORTS / "prong1_spirou_streaming_lbl_results.json").write_text(json.dumps(results, indent=2, default=str))
    print("\nSaved reports/prong1_spirou_streaming_lbl_results.json", flush=True)


if __name__ == "__main__":
    main()
