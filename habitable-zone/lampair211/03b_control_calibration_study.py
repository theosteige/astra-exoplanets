"""Step 3b: Deep control-only calibration study (ZERO target spectra accessed).

Tests and quantifies on the 134 non-target control spectra:
1. Noise-unbiased per-epoch LSF width sigma_k via PHOENIX-ACES HiRes (8460-8700 A Ca II IRT)
   and noise-debiased broadband red-arm differential broadening.
2. Plate/spectrograph RV zero-point offsets, fiber-position trends, spectral-type dependence,
   and leave-one-out empirical RMS before & after plate anchoring.
3. Exact 4-plate and 3-plate repeat star RV & broadening stability (genuine multi-epoch nulls).
4. Spectral-index (TiO5, CaH2, CaH3, Na8189) and activity (Halpha EW, Ca II IRT EW) stability.
"""
import gzip
import io
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar, minimize

CACHE_DIR = Path("lampair211/cache")
FITS_DIR = CACHE_DIR / "fits"
C_KMS = 299792.458

EXCL_STD = [
    (5560, 5600),  # OI 5577
    (6280, 6380),  # OI 6300, 6364 + O2 gamma
    (6545, 6585),  # Halpha
    (6855, 6960),  # O2 B-band
    (7150, 7350),  # H2O
    (7580, 7705),  # O2 A-band
    (8120, 8175),  # H2O
    (8215, 8380),  # H2O
]


def load_control_spectrum(obsid: int):
    raw = gzip.decompress((FITS_DIR / f"{obsid}.fits.gz").read_bytes())
    with fits.open(io.BytesIO(raw)) as hdul:
        d = hdul[1].data
        wl = np.asarray(d["WAVELENGTH"][0], dtype=np.float64)
        fl = np.asarray(d["FLUX"][0], dtype=np.float64)
        iv = np.asarray(d["IVAR"][0], dtype=np.float64)
        andm = np.asarray(d["ANDMASK"][0], dtype=np.int64)
    return wl, fl, iv, andm


def load_phoenix_irt():
    """Load PHOENIX-ACES HiRes (3500K, logg=5.0, [Fe/H]=-0.5) on 8350-8800 A vacuum."""
    z = np.load("rvsgrid211/templates/phoenix_rvsgrid_hires.npz")
    wl_a = z["wl_hires_nm"].astype(np.float64) * 10.0
    fl = z["t3500_g50_m05"].astype(np.float64)
    return wl_a, fl


def fit_phoenix_irt_width(wl, fl, iv, andm, ph_wl, ph_fl, v_init_kms=0.0):
    """Fit noiseless PHOENIX template convolved to Gaussian sigma_lsf (km/s) + shift v + linear continuum
    to observed spectrum in 8470-8700 A (Ca II IRT). Completely free of noise-smoothing bias!
    """
    # Convert PHOENIX to uniform log-lambda grid at 1 km/s step
    ln_min = np.log(8430.0)
    ln_max = np.log(8740.0)
    dv_grid = 1.0  # km/s
    dln = dv_grid / C_KMS
    ln_hi = np.arange(ln_min, ln_max, dln)
    wl_hi = np.exp(ln_hi)
    ph_hi = np.interp(wl_hi, ph_wl, ph_fl)
    ph_hi /= np.median(ph_hi)

    # Select observed pixels in 8475-8695 A
    sel = (wl >= 8475.0) & (wl <= 8695.0) & np.isfinite(fl) & np.isfinite(iv) & (iv > 0) & (andm == 0) & (fl > 0)
    if sel.sum() < 20:
        return np.nan, np.nan, np.nan, np.nan
    ln_obs = np.log(wl[sel])
    y = fl[sel] / np.median(fl[sel])
    w = iv[sel] * (np.median(fl[sel]) ** 2)
    x = (ln_obs - ln_obs.mean()) / (ln_obs.std() + 1e-12)

    def chi2_vs(params):
        v, sig = params
        if sig < 25.0 or sig > 180.0 or abs(v - v_init_kms) > 120.0:
            return 1e18
        sm = gaussian_filter1d(ph_hi, sig / dv_grid, mode="nearest")
        # Observed spectrum at rest-frame ln_rest = ln_obs - v/c
        mod = np.interp(ln_obs - v / C_KMS, ln_hi, sm)
        # Linear profile + continuum: y ~ (c0 + c1*x) * (1 + alpha*(mod - 1)) -> fit c0, c1, c2 linearly
        # Simpler & exact: y ~ a0 + a1*x + a2*(mod - 1) + a3*x*(mod - 1)? Use a0 + a1*x + a2*mod
        A = np.column_stack([np.ones_like(x), x, mod])
        Aw = A * np.sqrt(w)[:, None]
        yw = y * np.sqrt(w)
        coef, _, _, _ = np.linalg.lstsq(Aw, yw, rcond=None)
        if coef[2] <= 0.05:
            return 1e18
        res = yw - Aw @ coef
        return float(res @ res)

    # Coarse grid over (v, sig)
    best_val = 1e18
    best_p = (v_init_kms, 75.0)
    for sig0 in [50.0, 70.0, 90.0, 115.0]:
        for dv0 in [-20.0, 0.0, 20.0]:
            val = chi2_vs((v_init_kms + dv0, sig0))
            if val < best_val:
                best_val = val
                best_p = (v_init_kms + dv0, sig0)
    res = minimize(chi2_vs, best_p, method="Nelder-Mead", options={"xatol": 0.1, "fatol": 1e-4, "maxiter": 400})
    v_fit, sig_fit = float(res.x[0]), float(res.x[1])
    red_chi2 = float(res.fun) / max(1, int(sel.sum()) - 5)
    # Approximate error on sig_fit via curvature
    h = 2.0
    c0 = chi2_vs((v_fit, sig_fit))
    cp = chi2_vs((v_fit, sig_fit + h))
    cm = chi2_vs((v_fit, sig_fit - h))
    d2 = (cp - 2.0 * c0 + cm) / (h * h)
    sig_err = np.sqrt(2.0 / d2) * np.sqrt(max(1.0, red_chi2)) if d2 > 0 else np.nan
    return v_fit, sig_fit, sig_err, red_chi2


def spectral_indices_and_activity(wl, fl, iv, andm, z_est):
    """Measure TiO5, CaH2, CaH3, Na8189, Halpha EW (in A, positive=emission), Ca II IRT EWs in rest frame."""
    wrest = wl / (1.0 + z_est)
    ok = np.isfinite(fl) & np.isfinite(iv) & (iv > 0) & (andm == 0)

    def band_mean(a, b):
        m = ok & (wrest >= a) & (wrest <= b)
        if m.sum() < 2:
            return np.nan
        return float(np.average(fl[m], weights=iv[m]))

    # Note: LAMOST wavelengths are VACUUM; convert standard air index definitions by * 1.000275
    AIR2VAC = 1.000275
    c_tio = band_mean(7042 * AIR2VAC, 7046 * AIR2VAC)
    tio5 = band_mean(7126 * AIR2VAC, 7135 * AIR2VAC) / c_tio if np.isfinite(c_tio) and c_tio > 0 else np.nan
    cah2 = band_mean(6814 * AIR2VAC, 6846 * AIR2VAC) / c_tio if np.isfinite(c_tio) and c_tio > 0 else np.nan
    cah3 = band_mean(6960 * AIR2VAC, 6990 * AIR2VAC) / c_tio if np.isfinite(c_tio) and c_tio > 0 else np.nan
    na_num = band_mean(8179 * AIR2VAC, 8199 * AIR2VAC)
    na_den = 0.5 * (band_mean(8135 * AIR2VAC, 8165 * AIR2VAC) + band_mean(8215 * AIR2VAC, 8245 * AIR2VAC))
    na8189 = na_num / na_den if np.isfinite(na_den) and na_den > 0 else np.nan

    def line_ew(l0_vac, half_w, c1a, c1b, c2a, c2b):
        # Positive = emission, negative = absorption (Angstroms)
        m1 = ok & (wrest >= c1a) & (wrest <= c1b)
        m2 = ok & (wrest >= c2a) & (wrest <= c2b)
        ml = ok & (wrest >= l0_vac - half_w) & (wrest <= l0_vac + half_w)
        if m1.sum() < 2 or m2.sum() < 2 or ml.sum() < 3:
            return np.nan
        f1 = np.median(fl[m1]); w1 = 0.5 * (c1a + c1b)
        f2 = np.median(fl[m2]); w2 = 0.5 * (c2a + c2b)
        cont = f1 + (f2 - f1) * (wrest[ml] - w1) / (w2 - w1)
        if np.any(cont <= 0):
            return np.nan
        dw = np.gradient(wrest[ml])
        return float(np.sum((fl[ml] / cont - 1.0) * dw))

    ew_ha = line_ew(6564.61, 8.0, 6530.0, 6550.0, 6580.0, 6600.0)
    ew_ca1 = line_ew(8500.35, 7.0, 8470.0, 8488.0, 8512.0, 8526.0)
    ew_ca2 = line_ew(8544.44, 8.0, 8514.0, 8528.0, 8560.0, 8578.0)
    ew_ca3 = line_ew(8664.52, 8.0, 8632.0, 8648.0, 8680.0, 8698.0)
    ew_ca_sum = ew_ca1 + ew_ca2 + ew_ca3
    return {
        "tio5": tio5, "cah2": cah2, "cah3": cah3, "na8189": na8189,
        "ew_ha": ew_ha, "ew_ca1": ew_ca1, "ew_ca2": ew_ca2, "ew_ca3": ew_ca3, "ew_ca_sum": ew_ca_sum,
    }


def norm_segment(wl, fl, iv, mask, deg=3):
    good = mask & np.isfinite(fl) & np.isfinite(iv) & (iv > 0) & (fl > 0)
    if good.sum() < 25:
        return None, None, good
    x = (wl - wl[good].mean()) / max(1.0, wl[good].std())
    use = good.copy()
    for _ in range(2):
        idx = np.flatnonzero(use)
        coef = np.polyfit(x[idx], fl[idx], deg, w=np.sqrt(iv[idx]))
        cont = np.polyval(coef, x)
        res = (fl[idx] - cont[idx]) * np.sqrt(iv[idx])
        mad = np.median(np.abs(res - np.median(res))) * 1.4826 + 1e-6
        keep = np.abs(res - np.median(res)) < 4.0 * mad
        if keep.sum() >= 25:
            use[idx[~keep]] = False
    coef = np.polyfit(x[use], fl[use], deg, w=np.sqrt(iv[use]))
    cont = np.polyval(coef, x)
    ok = good & (cont > 0.05 * np.median(cont[good]))
    nf = np.ones_like(fl)
    niv = np.zeros_like(iv)
    nf[ok] = fl[ok] / cont[ok]
    niv[ok] = iv[ok] * (cont[ok] ** 2)
    return nf, niv, ok


def joint_self_template_rv(specs_list, wmin=6000.0, wmax=8850.0, exclude_ranges=EXCL_STD, deg_cont=3):
    """Simultaneously fit relative RVs dv_k (sum-to-zero) for K epochs of a star
    using an iteratively refined inverse-variance-weighted co-added self-template!
    Returns dv (length K), formal_err (length K), red_chi2 (length K), n_pix.
    """
    K = len(specs_list)
    dl = np.log(10.0) * 0.0001
    grid_ln = np.arange(np.log(wmin), np.log(wmax), dl)
    grid_wl = np.exp(grid_ln)

    # Normalize each epoch
    normed = []
    valid_all = np.ones(len(grid_ln), dtype=bool)
    for a, b in exclude_ranges:
        valid_all &= ~((grid_wl >= a - 4.0) & (grid_wl <= b + 4.0))
    valid_all[:5] = False
    valid_all[-5:] = False

    for wl, fl, iv, andm in specs_list:
        seg = (wl >= wmin - 20) & (wl <= wmax + 20) & (iv > 0) & (andm == 0)
        for a, b in exclude_ranges:
            seg &= ~((wl >= a) & (wl <= b))
        nf, niv, ok = norm_segment(wl, fl, iv, seg, deg=deg_cont)
        if nf is None:
            return np.full(K, np.nan), np.full(K, np.nan), np.full(K, np.nan), 0
        ln = np.log(wl)
        ok_g = np.interp(grid_ln, ln, ok.astype(float)) > 0.99
        valid_all &= ok_g
        normed.append((ln, nf, niv))

    if valid_all.sum() < 40:
        return np.full(K, np.nan), np.full(K, np.nan), np.full(K, np.nan), int(valid_all.sum())

    # Initialize dv = 0, iterate 4 times (leave-one-out template for each epoch to prevent self-noise bias!)
    dv = np.zeros(K, dtype=np.float64)
    errs = np.full(K, np.nan)
    rchi2 = np.full(K, np.nan)
    idx_v = np.flatnonzero(valid_all)
    gln_v = grid_ln[idx_v]
    x_v = (gln_v - gln_v.mean()) / (gln_v.std() + 1e-12)

    for it in range(5):
        # Build shifted arrays on full grid_ln
        f_sh = np.zeros((K, len(grid_ln)))
        iv_sh = np.zeros((K, len(grid_ln)))
        for k, (ln, nf, niv) in enumerate(normed):
            # Shift epoch k to rest frame: sample at grid_ln + dv[k]/c
            f_sh[k] = np.interp(grid_ln + dv[k] / C_KMS, ln, nf)
            iv_sh[k] = np.interp(grid_ln + dv[k] / C_KMS, ln, niv)

        new_dv = np.zeros(K)
        for k in range(K):
            # Leave-epoch-k-out co-added template
            mask_other = np.arange(K) != k
            w_sum = np.sum(iv_sh[mask_other], axis=0)
            tmpl = np.sum(iv_sh[mask_other] * f_sh[mask_other], axis=0) / np.maximum(1e-12, w_sum)
            iv_t = w_sum
            ln_k, nf_k, niv_k = normed[k]

            def obj(v_try):
                fk = np.interp(gln_v + v_try / C_KMS, ln_k, nf_k)
                ivk = np.interp(gln_v + v_try / C_KMS, ln_k, niv_k)
                w = (ivk * iv_t[idx_v]) / np.maximum(1e-12, ivk + iv_t[idx_v])
                diff = fk - tmpl[idx_v]
                sw = np.sum(w)
                m0 = np.sum(w * diff) / sw
                m1 = np.sum(w * diff * x_v) / np.sum(w * x_v * x_v)
                r = diff - m0 - m1 * x_v
                return float(np.sum(w * r * r))

            if it == 0:
                coarse = np.linspace(-60.0, 60.0, 61)
                cvals = [obj(v) for v in coarse]
                bi = int(np.argmin(cvals))
                lo, hi = coarse[max(0, bi - 2)], coarse[min(len(coarse) - 1, bi + 2)]
            else:
                lo, hi = dv[k] - 15.0, dv[k] + 15.0
            res = minimize_scalar(obj, bounds=(lo, hi), method="bounded", options={"xatol": 1e-3})
            new_dv[k] = float(res.x)
            if it == 4:
                h = 1.0
                c0 = obj(new_dv[k])
                cp = obj(new_dv[k] + h)
                cm = obj(new_dv[k] - h)
                d2 = (cp - 2.0 * c0 + cm) / (h * h)
                rc = c0 / max(1, len(idx_v) - 3)
                rchi2[k] = rc
                errs[k] = np.sqrt(2.0 / d2) * np.sqrt(max(1.0, rc)) if d2 > 0 else np.nan
        dv = new_dv - np.mean(new_dv)

    return dv, errs, rchi2, int(len(idx_v))


def main():
    man = pd.read_csv(CACHE_DIR / "control_manifest.csv")
    ph_wl, ph_fl = load_phoenix_irt()
    print(f"Loaded PHOENIX IRT template: {len(ph_wl)} pts, [{ph_wl[0]:.1f}, {ph_wl[-1]:.1f}] A")

    cache_spec = {}
    per_spec = []
    for _, r in man.iterrows():
        o = int(r["obsid"])
        wl, fl, iv, am = load_control_spectrum(o)
        cache_spec[o] = (wl, fl, iv, am)
        v0 = float(r["z_hdr"]) * C_KMS if np.isfinite(r["z_hdr"]) else 0.0
        v_irt, sig_irt, sig_err, rchi2_irt = fit_phoenix_irt_width(wl, fl, iv, am, ph_wl, ph_fl, v_init_kms=v0)
        idx_act = spectral_indices_and_activity(wl, fl, iv, am, r["z_hdr"] if np.isfinite(r["z_hdr"]) else 0.0)
        per_spec.append({
            "obsid": o, "uid": r["uid"], "plate_tag": r["plate_tag"],
            "spid": int(r["spid"]), "fiberid": int(r["fiberid"]),
            "subclass": r["subclass"], "snri": r["snri"],
            "temp_fp": r["temp_fp"], "seeing": r["seeing"],
            "v_pipe": v0, "v_irt": v_irt, "sig_irt": sig_irt, "sig_irt_err": sig_err, "rchi2_irt": rchi2_irt,
            **idx_act,
        })

    df_s = pd.DataFrame(per_spec)
    df_s.to_csv("lampair211/results/control_per_spectrum_metrics.csv", index=False)

    print("\n=== 1. NOISE-UNBIASED Ca II IRT LSF WIDTH sigma_irt (km/s) BY PLATE & SPID ===")
    for (pt, sp), grp in df_s.groupby(["plate_tag", "spid"]):
        if len(grp) < 4:
            continue
        ok = grp["sig_irt"].dropna()
        ok_dm = grp[grp["subclass"].astype(str).str.startswith("dM")]["sig_irt"].dropna()
        med = ok.median()
        mad = np.median(np.abs(ok - med)) * 1.4826
        print(f"  {pt} SPID={sp:2d} (N={len(ok):2d}, dM={len(ok_dm):2d}): sig_irt med={med:5.2f} km/s, MAD={mad:4.2f} km/s (R_eff~{C_KMS/(2.355*med):.0f})")

    print("\n=== 2. PAIRED DIFFERENTIAL LSF WIDTH delta(sig_irt) & delta(sig_irt^2) ON SAME-FIBER REPEATS ===")
    for label, t1, t2, sp in [("P1->P2 SPID=6", "P1", "P2", 6), ("P3->P4 SPID=2 (all)", "P3", "P4", 2), ("P3->P4 SPID=2 (dM)", "P3", "P4", 2)]:
        m = df_s[df_s.plate_tag == t1].merge(df_s[df_s.plate_tag == t2], on="uid", suffixes=("_1", "_2"))
        m = m[(m.spid_1 == sp) & (m.spid_2 == sp)]
        if "(dM)" in label:
            m = m[m.subclass_1.astype(str).str.startswith("dM")]
        ds = (m["sig_irt_2"] - m["sig_irt_1"]).dropna()
        ds2 = (m["sig_irt_2"] ** 2 - m["sig_irt_1"] ** 2).dropna()
        dv_irt = (m["v_irt_2"] - m["v_irt_1"]).dropna()
        print(f"  [{label}] N={len(ds)}:")
        print(f"    sig_1 med={m['sig_irt_1'].median():.2f}, sig_2 med={m['sig_irt_2'].median():.2f} km/s")
        print(f"    d(sig_irt)  : med={ds.median():+6.2f}, MAD={np.median(np.abs(ds-ds.median()))*1.4826:5.2f} km/s")
        print(f"    d(sig_irt^2): med={ds2.median():+7.1f}, MAD={np.median(np.abs(ds2-ds2.median()))*1.4826:6.1f} (km/s)^2  (equiv sqrt|MAD|={np.sqrt(np.median(np.abs(ds2-ds2.median()))*1.4826):.1f} km/s)")
        print(f"    d(v_irt)    : med={dv_irt.median():+6.2f}, MAD={np.median(np.abs(dv_irt-dv_irt.median()))*1.4826:5.2f} km/s")

    print("\n=== 3. SPECTRAL INDEX & ACTIVITY STABILITY ON dM REPEAT CONTROLS ===")
    dm_pairs = df_s[df_s.subclass.astype(str).str.startswith("dM")]
    for label, t1, t2 in [("P1->P2 dM", "P1", "P2"), ("P3->P4 dM", "P3", "P4")]:
        m = dm_pairs[dm_pairs.plate_tag == t1].merge(dm_pairs[dm_pairs.plate_tag == t2], on="uid", suffixes=("_1", "_2"))
        print(f"  [{label}] N={len(m)}:")
        for col in ["tio5", "cah2", "cah3", "na8189", "ew_ha", "ew_ca_sum"]:
            d = (m[f"{col}_2"] - m[f"{col}_1"]).dropna()
            print(f"    d({col:9s}): med={d.median():+.4f}, MAD={np.median(np.abs(d-d.median()))*1.4826:.4f}")

    print("\n=== 4. JOINT MULTI-EPOCH SELF-TEMPLATE RV ON 3- & 4-PLATE CROSS-FIELD REPEATS ===")
    counts = df_s.groupby("uid")["plate_tag"].nunique()
    multi_uids = counts[counts >= 3].index
    multi_rows = []
    for uid in sorted(multi_uids):
        sub = df_s[df_s.uid == uid].sort_values("plate_tag")
        specs = [cache_spec[int(o)] for o in sub["obsid"]]
        dv, errs, rchi2, npix = joint_self_template_rv(specs)
        # Also per-epoch IRT width deviation
        sig_dev = sub["sig_irt"].to_numpy() - np.nanmedian(sub["sig_irt"].to_numpy())
        for i, (_, r) in enumerate(sub.iterrows()):
            multi_rows.append({
                "uid": uid, "n_plates": len(sub), "plate_tag": r["plate_tag"],
                "spid": r["spid"], "subclass": r["subclass"], "snri": r["snri"],
                "dv_self": dv[i], "err_self": errs[i], "rchi2_self": rchi2[i],
                "sig_irt": r["sig_irt"], "sig_dev": sig_dev[i],
                "v_pipe_dev": r["v_pipe"] - sub["v_pipe"].mean(),
            })
    df_m = pd.DataFrame(multi_rows)
    df_m.to_csv("lampair211/results/control_multi_plate_joint.csv", index=False)

    # Compute plate zero-points from multi-plate stars (relative to mean of plates)
    print("  Per-plate median dv_self across 3- & 4-plate repeats:")
    for pt, g in df_m.groupby("plate_tag"):
        med = g["dv_self"].median()
        mad = np.median(np.abs(g["dv_self"] - med)) * 1.4826
        print(f"    {pt} (N={len(g):2d}): med={med:+6.2f}, MAD={mad:5.2f} km/s | v_pipe_dev MAD={np.median(np.abs(g['v_pipe_dev']-g['v_pipe_dev'].median()))*1.4826:5.2f} km/s")

    print("\n  4-plate repeat stars (exact same cadence as target!):")
    sub4 = df_m[df_m["n_plates"] == 4]
    piv4 = sub4.pivot(index=["uid", "subclass"], columns="plate_tag", values="dv_self")
    piv4["span_kms"] = piv4.max(axis=1) - piv4.min(axis=1)
    piv4["rms_kms"] = piv4[["P1", "P2", "P3", "P4"]].std(axis=1, ddof=1)
    print(piv4.round(2).to_string())

    # Check fiber-ID slope on P1->P2 SPID=6 and P3->P4 SPID=2 from exploratory csv
    ep = pd.read_csv("lampair211/results/control_exploratory_pairs.csv")
    print("\n=== 5. FIBER-ID SLOPE CHECK ON SAME-SPECTROGRAPH PAIRS ===")
    for grp_name in ["P1->P2 SPID=6 (same fiber!)", "P3->P4 SPID=2 (dM same fiber)", "P3->P4 SPID=2 (K same fiber)"]:
        g = ep[ep["group"] == grp_name].dropna(subset=["dv_red"])
        # Clip obvious >5 sigma outlier (potential real binary) for slope test
        med = g["dv_red"].median()
        mad = np.median(np.abs(g["dv_red"] - med)) * 1.4826 + 0.1
        inlier = g[np.abs(g["dv_red"] - med) < 4.0 * mad]
        slope, intercept = np.polyfit(inlier["fib1"], inlier["dv_red"], 1)
        r_corr = np.corrcoef(inlier["fib1"], inlier["dv_red"])[0, 1]
        print(f"  [{grp_name}] inliers={len(inlier)}/{len(g)}: med={med:+.2f}, MAD={mad:.2f}, std={inlier['dv_red'].std():.2f}, slope={slope*100:+.2f} km/s per 100 fibers (r={r_corr:+.2f})")


if __name__ == "__main__":
    main()
