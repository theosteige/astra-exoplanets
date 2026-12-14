"""Prospective companion detector for Gaia DR4 BP/RP epoch spectra (XpEpochSpectrum).

Strict data-hygiene contract:
- During development and calibration (this module's learn loaders), ONLY the
  preassigned 156 non-target learning sources (case == 'learn' in verified
  roles.csv) and local learn_*.parquet files under red/XpEpochSpectrum and
  red/EpochImage may be read.
- Hard internal split within the 156 learning stars via deterministic SHA-256:
    * cal_dev (93 stars): Leave-Star-Out calibration, model selection, and
      frozen-model fitting.
    * holdout_learn (63 stars): Untouched internal withheld test set evaluated
      only after freezing the detector and thresholds.
- Audit rows (87 stars) and target (EPIC 211904757) are NEVER accessed by this
  package; however, the core detector API (`extract_star_transits`,
  `prepare_star`, `score_path`, `score_map`, `apply_frozen_detector`) is fully
  portable so an external caller can seal and apply the frozen model later.
"""
from __future__ import annotations

import glob
import hashlib
import json
import math
import os
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from astropy.io.votable import parse_single_table
from scipy.interpolate import CubicSpline, make_lsq_spline
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.optimize import minimize
from scipy.special import ndtr

# ---------------------------------------------------------------------------
# Paths and constants (relative to workspace root, strictly read-only inputs)
# ---------------------------------------------------------------------------
ROOT = Path(__file__).resolve().parents[1]
RED_REPORT_DIR = ROOT / "astra-exoplanets/habitable-zone/reports/epic211904757/gaia_images/red"
RED_PIXEL_DIR = ROOT / "external_pixels/211904757/optical/field/red"
ULTRA_DIR = ROOT / "ultra211"
UCD_CONTRAST_CSV = ULTRA_DIR / "results/ucd_contrasts_mass_age.csv"
BTSETTL_NPZ = ULTRA_DIR / "data/spectra/btsettl_grid.npz"
BTSETTL_SYNTH_CSV = ULTRA_DIR / "results/btsettl_synth_bc_colors.csv"
PYHAMMER_NPZ = ULTRA_DIR / "data/spectra/pyhammer_ml_templates.npz"
PYHAMMER_SYNTH_CSV = ULTRA_DIR / "results/pyhammer_synth_colors.csv"
FILT_DIR = ULTRA_DIR / "data/filters"

TARGET_SOURCE_ID = 661830797843299840  # EPIC 211904757 (strictly forbidden here)
PLAN_LOCK_SHA256 = "45aaa5cb6bcab804d1a28423e55a7bdfae2df96763ecf2b473f34b56a68647ce"

# Band pseudo-wavelength analysis windows and calibration knot grids
BAND_CFG = {
    "rp": dict(
        u_lo=4.0,
        u_hi=56.0,
        c_lo=10.0,
        c_hi=50.0,
        u_cal=np.arange(6.0, 55.0, 2.0),
        sign_disp=+1.0,
        lam_mid=8000.0,
        filt_file="GAIA3_RP.vot",
        floor_early=0.013,
        floor_late=0.009,
        phot_scale=1.12,
        early_cut_day=2050.0,
        canonical_teff=2500.0,
    ),
    "bp": dict(
        u_lo=6.0,
        u_hi=50.0,
        c_lo=12.0,
        c_hi=42.0,
        u_cal=np.arange(8.0, 49.0, 2.0),
        sign_disp=-1.0,
        lam_mid=5200.0,
        filt_file="GAIA3_BP.vot",
        floor_early=0.016,
        floor_late=0.012,
        phot_scale=1.12,
        early_cut_day=2050.0,
        canonical_teff=2900.0,
    ),
}

# Fine LUT grid in pseudo-wavelength u for fast companion evaluation
LUT_UMIN = -15.0
LUT_USTEP = 0.05
LUT_UMAX = 75.0
LUT_GRID = np.arange(LUT_UMIN, LUT_UMAX + LUT_USTEP * 0.5, LUT_USTEP)
U_MEAN_GRID = np.arange(0.0, 60.5, 0.5)
IDX60 = np.arange(60)
AC_HALF_WIDTH_MAS = 1060.0  # 12 AC pixels * 176.8 mas/px / 2
AC_PIXEL_MAS = 176.8
GAIA_TDI_EXP_S = 4.42       # Effective BP/RP CCD transit integration time (s)

# Standard 2D blind search grid (40-500 mas x 0-350 deg)
DEFAULT_RHOS = np.array([40., 60., 80., 100., 130., 170., 220., 280., 350., 425., 500.])
DEFAULT_PAS = np.arange(0.0, 360.0, 10.0)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Strict Learn-Only Metadata & Parquet Verification / Loading
# ---------------------------------------------------------------------------
def load_verified_learn_meta() -> pd.DataFrame:
    """Verify red/plan.sha256 and return ONLY the 156 preassigned learn stars."""
    plan_sha_path = RED_REPORT_DIR / "plan.sha256"
    assert sha256_file(plan_sha_path) == PLAN_LOCK_SHA256, "plan.sha256 lock mismatch"
    for line in plan_sha_path.read_text().splitlines():
        digest, rel = line.split(maxsplit=1)
        assert sha256_file(RED_REPORT_DIR / rel) == digest, f"Hash mismatch for {rel}"

    roles = pd.read_csv(RED_REPORT_DIR / "roles.csv", index_col="source_id")
    learn = roles[roles["case"] == "learn"].copy().sort_index()
    assert len(learn) == 156, f"Expected 156 learn sources, got {len(learn)}"
    assert TARGET_SOURCE_ID not in learn.index, "Target source must never be in learn"
    assert (learn["case"] == "learn").all()

    # Deterministic hard internal split: ~60% cal_dev (93), ~40% holdout_learn (63)
    learn["split"] = [
        "holdout_learn"
        if int(hashlib.sha256(f"xp_learn_split_v1_{sid}".encode()).hexdigest()[:8], 16) % 3 == 0
        else "cal_dev"
        for sid in learn.index
    ]
    return learn


def _verified_learn_parquets(kind: str, allowed_ids: set) -> List[Path]:
    """Return verified learn_*.parquet paths for kind in {'XpEpochSpectrum','EpochImage'}."""
    assert kind in ("XpEpochSpectrum", "EpochImage")
    manifest = json.loads((RED_REPORT_DIR / f"{kind}_inputs.json").read_bytes())
    paths: List[Path] = []
    for rec in manifest:
        assert rec["lock"] == PLAN_LOCK_SHA256
        for name, expected_hash in rec["selected"].items():
            if not name.startswith("learn_"):
                continue  # NEVER touch audit_*.parquet
            assert set(rec["sources"]["learn"]) <= allowed_ids
            p = RED_PIXEL_DIR / kind / name
            assert p.is_file(), f"Missing {p}"
            assert sha256_file(p) == expected_hash, f"SHA-256 mismatch on {p}"
            paths.append(p)
    assert paths, f"No verified learn parquets found for {kind}"
    return sorted(paths)


def load_learn_tables(split: str) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load verified learn XP and EpochImage rows restricted strictly to `split`.

    Parameters
    ----------
    split : {'cal_dev', 'holdout_learn'}
        Explicit split selector to prevent accidental cross-split mixing.
    """
    assert split in ("cal_dev", "holdout_learn"), f"Invalid split: {split}"
    learn = load_verified_learn_meta()
    all_learn_ids = set(learn.index.tolist())
    meta = learn[learn["split"] == split].copy()
    want_ids = set(meta.index.tolist())

    xp_paths = _verified_learn_parquets("XpEpochSpectrum", all_learn_ids)
    im_paths = _verified_learn_parquets("EpochImage", all_learn_ids)

    xp_cols = [
        "source_id", "transit_id", "bp_obs_time", "rp_obs_time",
        "bp_pseudo_wavelength", "bp_flux", "bp_flux_error", "bp_masked_samples",
        "rp_pseudo_wavelength", "rp_flux", "rp_flux_error", "rp_masked_samples",
        "bp_gate", "rp_gate", "window_class",
        "bp_ccd_info_flags", "bp_ccd_proc_flags", "rp_ccd_info_flags", "rp_ccd_proc_flags",
        "bp_ac_window_centre", "bp_ac_ce", "bp_ac_rate",
        "rp_ac_window_centre", "rp_ac_ce", "rp_ac_rate",
    ]
    im_cols = [
        "source_id", "transit_id", "ccd_row", "g_class",
        "scan_pos_angle", "sample_size_al", "parallax_factor_al", "parallax_factor_ac",
    ]

    xp_parts = []
    for p in xp_paths:
        df = pq.ParquetFile(p).read(columns=xp_cols, use_threads=False).to_pandas()
        assert set(df["source_id"]) <= all_learn_ids and TARGET_SOURCE_ID not in set(df["source_id"])
        df = df[df["source_id"].isin(want_ids)]
        if len(df):
            xp_parts.append(df)
    im_parts = []
    for p in im_paths:
        df = pq.ParquetFile(p).read(columns=im_cols, use_threads=False).to_pandas()
        assert set(df["source_id"]) <= all_learn_ids and TARGET_SOURCE_ID not in set(df["source_id"])
        df = df[df["source_id"].isin(want_ids)]
        if len(df):
            im_parts.append(df)

    xp_df = pd.concat(xp_parts, ignore_index=True)
    im_df = pd.concat(im_parts, ignore_index=True)
    assert set(xp_df["source_id"]) <= want_ids
    assert set(im_df["source_id"]) <= want_ids
    return meta, xp_df, im_df


# ---------------------------------------------------------------------------
# Portable Star-Transit Extraction (Usable on ANY Gaia DR4 XP + EpochImage)
# ---------------------------------------------------------------------------
def extract_star_transits(
    xp_df: pd.DataFrame,
    im_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    band: str = "rp",
    min_transits: int = 25,
) -> Dict[int, List[dict]]:
    """Join XP and EpochImage on (source_id, transit_id) and extract clean transits.

    This function is completely agnostic to learn/audit/target: pass any
    conforming Gaia DR4 `XpEpochSpectrum`, `EpochImage`, and source metadata
    (`bp_rp`, `phot_g_mean_mag`, indexed by `source_id`).
    """
    cfg = BAND_CFG[band]
    u_lo, u_hi, c_lo, c_hi = cfg["u_lo"], cfg["u_hi"], cfg["c_lo"], cfg["c_hi"]

    im_sub = im_df[["source_id", "transit_id", "ccd_row", "scan_pos_angle", "sample_size_al"]].drop_duplicates(
        subset=["source_id", "transit_id"]
    )
    m = xp_df.merge(im_sub, on=["source_id", "transit_id"], how="inner")
    m = m.join(meta_df[["bp_rp", "phot_g_mean_mag"]], on="source_id", how="inner")
    m["fov"] = (m["transit_id"].to_numpy(dtype=np.int64) >> 15) & 3

    out: Dict[int, List[dict]] = {}
    for sid, g in m.groupby("source_id"):
        rows: List[dict] = []
        for r in g.itertuples(index=False):
            sp = [float(v) for v in r.scan_pos_angle if v is not None and math.isfinite(float(v))]
            dwl = [float(v) for v in r.sample_size_al if v is not None and math.isfinite(float(v))]
            if not sp or not dwl:
                continue
            gate = int(getattr(r, f"{band}_gate"))
            pf = int(getattr(r, f"{band}_ccd_proc_flags"))
            # Instrumental quality cuts (blind to companion signal):
            # window_class==0 (1D standard), gate==4 (ungated), bits 0&1 clear, bit 11 set
            if int(r.window_class) != 0 or gate != 4 or (pf & 3) != 0 or ((pf >> 11) & 1) == 0:
                continue
            ua = getattr(r, f"{band}_pseudo_wavelength")
            fa = getattr(r, f"{band}_flux")
            ea = getattr(r, f"{band}_flux_error")
            ma = getattr(r, f"{band}_masked_samples")
            if ua is None or fa is None or ea is None or len(ua) != 60:
                continue
            ua = np.asarray(ua, dtype=np.float64)
            fa = np.asarray(fa, dtype=np.float64)
            ea = np.asarray(ea, dtype=np.float64)
            du_pix = float(np.median(np.diff(ua)))
            if not (0.85 <= du_pix <= 1.15):
                continue
            mask = np.zeros(60, dtype=bool)
            if ma is not None and len(ma):
                mi = np.asarray(ma, dtype=int)
                mi = mi[(mi >= 0) & (mi < 60)]
                mask[mi] = True
            good = (
                (~mask)
                & np.isfinite(ua)
                & np.isfinite(fa)
                & np.isfinite(ea)
                & (ea > 0.0)
                & (ua >= u_lo)
                & (ua <= u_hi)
            )
            if int(good.sum()) < 40:
                continue
            edge = good & ((ua < c_lo) | (ua > c_hi))
            bg0 = float(np.median(fa[edge])) if int(edge.sum()) >= 4 else 0.0
            core = good & (ua >= c_lo) & (ua <= c_hi)
            fsum = float(np.sum(fa[core] - bg0))
            if not math.isfinite(fsum) or fsum <= 0.0:
                continue
            acce_raw = getattr(r, f"{band}_ac_ce")
            acw_raw = getattr(r, f"{band}_ac_window_centre")
            acrt_raw = getattr(r, f"{band}_ac_rate")
            obst_raw = getattr(r, f"{band}_obs_time")
            rows.append(
                dict(
                    sid=int(sid),
                    tid=int(r.transit_id),
                    psi=float(np.median(sp)),
                    dw=float(np.median(dwl)),
                    t=float(obst_raw),
                    u=ua,
                    y=fa / du_pix,   # flux density per unit pseudo-wavelength u
                    e=ea / du_pix,
                    good=good,
                    fsum=fsum,
                    bg0=bg0 / du_pix,
                    du_pix=du_pix,
                    fr=int(r.fov * 7 + int(r.ccd_row) - 1),
                    acce=float(acce_raw) if (acce_raw is not None and math.isfinite(float(acce_raw))) else 0.0,
                    acw=float(acw_raw) if (acw_raw is not None and math.isfinite(float(acw_raw))) else 1000.0,
                    acrt=float(acrt_raw) if (acrt_raw is not None and math.isfinite(float(acrt_raw))) else 0.0,
                    col=float(r.bp_rp),
                    gmag=float(r.phot_g_mean_mag),
                )
            )
        if len(rows) >= min_transits:
            rows.sort(key=lambda x: x["t"])
            out[int(sid)] = rows
    return out


# ---------------------------------------------------------------------------
# Static Templates, Filter Curves, Dispersion Fit & Coeval Contrast Library
# ---------------------------------------------------------------------------
def load_gaia_filter(filt_file: str) -> Tuple[np.ndarray, np.ndarray]:
    tab = parse_single_table(str(FILT_DIR / filt_file)).to_table()
    return np.asarray(tab["Wavelength"], dtype=np.float64), np.asarray(tab["Transmission"], dtype=np.float64)


def load_static_template_libraries() -> dict:
    """Load static BT-Settl, PyHammer M/L, Gaia passbands, and coeval UCD table."""
    ucd = pd.read_csv(UCD_CONTRAST_CSV)
    bt_npz = np.load(BTSETTL_NPZ)
    bt_syn = pd.read_csv(BTSETTL_SYNTH_CSV)
    ph_npz = np.load(PYHAMMER_NPZ)
    ph_syn = pd.read_csv(PYHAMMER_SYNTH_CSV)
    w_rp, T_rp = load_gaia_filter("GAIA3_RP.vot")
    w_bp, T_bp = load_gaia_filter("GAIA3_BP.vot")
    return dict(
        ucd=ucd,
        bt_wave=bt_npz["wave_A"].astype(np.float64),
        bt_flux=bt_npz["flux"].astype(np.float64),
        bt_syn=bt_syn,
        ph_wave=ph_npz["wave_A"].astype(np.float64),
        ph_flux=np.nan_to_num(ph_npz["flux"].astype(np.float64), nan=0.0),
        ph_syn=ph_syn,
        filters={"rp": (w_rp, T_rp), "bp": (w_bp, T_bp)},
    )


def forward_spectrum_to_u(
    wave_A: np.ndarray,
    flux_flam: np.ndarray,
    filt_wave: np.ndarray,
    filt_trans: np.ndarray,
    disp_params: Sequence[float],
    band: str,
    u_out: np.ndarray,
) -> np.ndarray:
    """Map physical F_lambda spectrum to normalized Gaia pseudo-wavelength density S(u)."""
    cfg = BAND_CFG[band]
    u0, c1, c2, c3, sig_u = disp_params
    sign_d = cfg["sign_disp"]
    lam_mid = cfg["lam_mid"]

    T_lam = np.interp(wave_A, filt_wave, filt_trans, left=0.0, right=0.0)
    phot = np.maximum(flux_flam * wave_A, 0.0)
    x = (wave_A - lam_mid) / 1000.0
    u_of_l = u0 + sign_d * (c1 * x + c2 * x**2 + c3 * x**3)

    pass_m = T_lam > 0.005
    du_dl = np.gradient(u_of_l, wave_A)
    if sign_d > 0 and np.any(du_dl[pass_m] <= 1e-6):
        return np.zeros_like(u_out)
    if sign_d < 0 and np.any(du_dl[pass_m] >= -1e-6):
        return np.zeros_like(u_out)

    uf = np.arange(-15.0, 75.0, 0.25)
    wt = np.maximum(phot * T_lam * np.gradient(wave_A), 0.0)
    edges = np.r_[uf - 0.125, uf[-1] + 0.125]
    hist, _ = np.histogram(u_of_l, bins=edges, weights=wt)
    sm = gaussian_filter1d(hist, max(float(sig_u), 0.25) / 0.25)
    area = float(np.sum(sm) * 0.25)
    if area <= 0.0:
        return np.zeros_like(u_out)
    sm /= area
    spl = CubicSpline(uf, sm, extrapolate=False)
    out = np.nan_to_num(spl(u_out), nan=0.0)
    return np.maximum(out, 0.0)


def fit_dispersion_from_cal_stars(
    cal_stars: Dict[int, List[dict]],
    libs: dict,
    band: str,
) -> Tuple[np.ndarray, dict]:
    """Fit 5-param prism dispersion + LSF width strictly on `cal_dev` stars."""
    cfg = BAND_CFG[band]
    u_obs = np.arange(cfg["u_lo"] + 2.0, cfg["u_hi"] - 1.5, 1.0)
    bins = [("blue_M", 1.98, 2.15), ("mid_M", 2.25, 2.50), ("red_M", 2.60, 3.25)]
    emp_specs, bin_cols, bin_counts = {}, {}, {}

    for name, c0, c1 in bins:
        acc, cols = [], []
        for sid, rows in cal_stars.items():
            col = rows[0]["col"]
            if not (c0 <= col <= c1):
                continue
            cols.append(col)
            for x in rows:
                good = x["good"]
                y_sub = x["y"][good] - x["bg0"]
                yi = np.interp(u_obs, x["u"][good], y_sub, left=0.0, right=0.0)
                s = float(np.sum(yi))
                if s > 0.0:
                    acc.append(yi / s)
        emp_specs[name] = np.median(acc, axis=0)
        emp_specs[name] /= float(np.sum(emp_specs[name]))
        bin_cols[name] = float(np.median(cols))
        bin_counts[name] = len(cols)

    bt_syn = libs["bt_syn"]
    s5 = bt_syn[(bt_syn["logg"] == 5.0) & (bt_syn["mh"] == 0.0)].sort_values("BP_minus_RP")
    bt_cols = s5["BP_minus_RP"].to_numpy()
    bt_idxs = s5.index.to_numpy()
    w_bt, f_bt = libs["bt_wave"], libs["bt_flux"]
    w_f, T_f = libs["filters"][band]
    Tf_bt = np.interp(w_bt, w_f, T_f, left=0.0, right=0.0)

    def interp_bt_flam(target_col: float) -> np.ndarray:
        j = int(np.clip(np.searchsorted(bt_cols, target_col), 1, len(bt_cols) - 1))
        t = float(np.clip((target_col - bt_cols[j - 1]) / max(bt_cols[j] - bt_cols[j - 1], 1e-6), 0.0, 1.0))
        fl1 = f_bt[bt_idxs[j - 1]].copy()
        fl2 = f_bt[bt_idxs[j]].copy()
        fl1 /= np.trapezoid(fl1 * w_bt * Tf_bt, w_bt)
        fl2 /= np.trapezoid(fl2 * w_bt * Tf_bt, w_bt)
        return (1.0 - t) * fl1 + t * fl2

    mod_flams = {name: interp_bt_flam(bin_cols[name]) for name in emp_specs}

    def loss(p):
        if p[4] < 0.4 or p[4] > 3.8:
            return 1e9
        err = 0.0
        for name in emp_specs:
            pred = forward_spectrum_to_u(w_bt, mod_flams[name], w_f, T_f, p, band, u_obs)
            s = float(np.sum(pred))
            if s <= 0:
                return 1e9
            pred /= s
            err += float(np.sum((pred - emp_specs[name]) ** 2))
        return err

    p0 = [31.0, 9.7, -1.1, 0.14, 2.0] if band == "rp" else [20.6, 7.0, -2.7, 0.5, 1.3]
    res = minimize(loss, p0, method="Nelder-Mead", options={"maxiter": 5000})
    p_best = np.asarray(res.x, dtype=np.float64)

    diag = dict(params=p_best.tolist(), rms_by_bin={}, bin_cols=bin_cols, bin_stars=bin_counts)
    for name in emp_specs:
        pred = forward_spectrum_to_u(w_bt, mod_flams[name], w_f, T_f, p_best, band, u_obs)
        pred /= float(np.sum(pred))
        diag["rms_by_bin"][name] = float(np.sqrt(np.mean((pred - emp_specs[name]) ** 2)))
    return p_best, diag


def build_btsettl_lut(teff: float, disp_params: Sequence[float], libs: dict, band: str) -> np.ndarray:
    """Build normalized companion density LUT on LUT_GRID from BT-Settl logg=5.0."""
    bt_syn = libs["bt_syn"]
    s5 = bt_syn[(bt_syn["logg"] == 5.0) & (bt_syn["mh"] == 0.0)].sort_values("teff")
    teffs = s5["teff"].to_numpy()
    idxs = s5.index.to_numpy()
    j = int(np.clip(np.searchsorted(teffs, teff), 1, len(teffs) - 1))
    wt = float(np.clip((teff - teffs[j - 1]) / max(teffs[j] - teffs[j - 1], 1e-6), 0.0, 1.0))
    w_bt = libs["bt_wave"]
    w_f, T_f = libs["filters"][band]
    Tf = np.interp(w_bt, w_f, T_f, left=0.0, right=0.0)
    fl1 = libs["bt_flux"][idxs[j - 1]].copy()
    fl2 = libs["bt_flux"][idxs[j]].copy()
    fl1 /= np.trapezoid(fl1 * w_bt * Tf, w_bt)
    fl2 /= np.trapezoid(fl2 * w_bt * Tf, w_bt)
    fl = (1.0 - wt) * fl1 + wt * fl2
    return forward_spectrum_to_u(w_bt, fl, w_f, T_f, disp_params, band, LUT_GRID)


def build_pyhammer_lut(spt: str, disp_params: Sequence[float], libs: dict, band: str) -> np.ndarray:
    """Build normalized empirical PyHammer M/L template LUT on LUT_GRID."""
    ph_syn = libs["ph_syn"]
    sub = ph_syn[(ph_syn["spt"] == spt) & (ph_syn["feh"] == 0.0)]
    if not len(sub):
        sub = ph_syn[ph_syn["spt"] == spt]
    idx = int(sub.index[0])
    w_f, T_f = libs["filters"][band]
    return forward_spectrum_to_u(libs["ph_wave"], libs["ph_flux"][idx], w_f, T_f, disp_params, band, LUT_GRID)


def eval_lut(lut: np.ndarray, u_query: np.ndarray) -> np.ndarray:
    idx = (u_query - LUT_UMIN) / LUT_USTEP
    i0 = np.clip(idx.astype(np.int64), 0, len(lut) - 2)
    frac = np.clip(idx - i0, 0.0, 1.0)
    return lut[i0] * (1.0 - frac) + lut[i0 + 1] * frac


def coeval_companion_props(
    dG: float,
    libs: dict,
    host_bprp: float = 2.30,
    age_gyr: float = 5.0,
    variant: str = "nom",
) -> dict:
    """Interpolate coeval (dRP, dBP, Teff2, PyHammer SpT) from ucd_contrasts_mass_age.csv.

    For dG below the table minimum (~2.88 at 5 Gyr, i.e., dG in [2.0, 2.88]),
    smoothly bridges along the BT-Settl logg=5.0 main sequence.
    """
    ucd = libs["ucd"]
    u_age = ucd[ucd["age_gyr"] == age_gyr].sort_values(f"dG_{variant}")
    dg_col = u_age[f"dG_{variant}"].to_numpy()
    drp_col = u_age[f"dRP_{variant}"].to_numpy()
    teff_col = u_age["Teff2_K"].to_numpy()
    mass_col = u_age["mass_msun"].to_numpy()

    s5 = libs["bt_syn"][(libs["bt_syn"]["logg"] == 5.0) & (libs["bt_syn"]["mh"] == 0.0)].sort_values("teff")
    if dG >= dg_col[0]:
        dRP = float(np.interp(dG, dg_col, drp_col))
        teff2 = float(np.interp(dG, dg_col, teff_col))
        mass2 = float(np.interp(dG, dg_col, mass_col))
    else:
        # Smooth physical bridge from dG_min (~2.9, ~3055 K) to dG=2.0 (~3235 K)
        frac = (dg_col[0] - dG) / max(dg_col[0] - 2.0, 0.2)
        dg_minus_drp = float((dg_col[0] - drp_col[0]) * (1.0 - 0.45 * frac))
        dRP = float(dG - dg_minus_drp)
        teff2 = float(teff_col[0] + 180.0 * frac)
        mass2 = float(mass_col[0] + 0.045 * frac)

    bprp2 = float(np.interp(teff2, s5["teff"], s5["BP_minus_RP"]))
    dBP = float(dRP + (bprp2 - host_bprp))

    # Nearest empirical PyHammer spectral type for template-mismatch stress tests
    spt_map = [(3150, "M4"), (2980, "M5"), (2820, "M6"), (2650, "M7"), (2480, "M8"), (2300, "M9"), (2150, "L0"), (1980, "L1"), (1800, "L2"), (0, "L3")]
    spt = "L3"
    for t_cut, label in spt_map:
        if teff2 >= t_cut:
            spt = label
            break

    return dict(
        dG=float(dG),
        dRP=dRP,
        dBP=dBP,
        rG=float(10.0 ** (-0.4 * dG)),
        rRP=float(10.0 ** (-0.4 * dRP)),
        rBP=float(10.0 ** (-0.4 * dBP)),
        teff2=teff2,
        mass2=mass2,
        spt=spt,
        age_gyr=float(age_gyr),
        variant=variant,
    )


# ---------------------------------------------------------------------------
# Single-Star Robust Spline Fit & Out-of-Star Instrumental Calibration
# ---------------------------------------------------------------------------
def feature_vector(x: dict, early_cut_day: float = 2050.0) -> np.ndarray:
    """37-feature instrumental state vector (purely housekeeping/geometry)."""
    v = np.zeros(37, dtype=np.float64)
    fr = int(x["fr"])
    v[fr] = 1.0
    v[14 + fr] = x["col"] - 2.3
    acw = (x["acw"] - 1000.0) / 1000.0
    tm = (x["t"] - 2600.0) / 1000.0
    early = 1.0 if x["t"] < early_cut_day else 0.0
    fov = float(fr // 7)
    v[28:] = [acw, acw**2, x["acce"], x["acce"] ** 2, x["acrt"], tm, tm**2, early, early * fov]
    return v


def prepare_star(raw_rows: List[dict], band: str = "rp", min_transits: int = 25) -> Optional[dict]:
    """Fit robust single-star mean spectrum S1(u) and apply isolated-spike CR guard.

    Works identically on unaltered and injected raw fluxes (so any attenuation
    from S1(u) fitting or spike rejection is faithfully preserved).
    """
    cfg = BAND_CFG[band]
    u_lo, u_hi, u_cal = cfg["u_lo"], cfg["u_hi"], cfg["u_cal"]
    t_knots = np.r_[np.repeat(u_lo - 1.0, 4), np.arange(u_lo + 2.0, u_hi - 1.5, 1.5), np.repeat(u_hi + 1.0, 4)]

    fmed = float(np.median([x["fsum"] for x in raw_rows]))
    r0 = [x for x in raw_rows if 0.5 * fmed <= x["fsum"] <= 1.5 * fmed]
    if len(r0) < min_transits:
        return None

    ua = np.concatenate([x["u"][x["good"]] for x in r0])
    ya = np.concatenate([(x["y"][x["good"]] - x["bg0"]) / x["fsum"] for x in r0])
    ea = np.concatenate([x["e"][x["good"]] / x["fsum"] for x in r0])
    oi = np.argsort(ua)
    us, ys, es = ua[oi], ya[oi], ea[oi]
    ws = 1.0 / np.maximum(es, 1e-6)

    spl = make_lsq_spline(us, ys, t_knots, w=ws, k=3)
    for _ in range(3):
        rz = (ys - spl(us)) / np.maximum(es, 1e-6)
        hub = np.where(np.abs(rz) <= 3.0, 1.0, np.where(np.abs(rz) <= 15.0, 3.0 / np.abs(rz), 0.0))
        spl = make_lsq_spline(us, ys, t_knots, w=ws * np.sqrt(hub), k=3)
    dspl = spl.derivative(1)

    clean = []
    for x in r0:
        u, y, e, good = x["u"], x["y"], x["e"], x["good"]
        S1 = spl(u)
        dS1 = dspl(u)
        sig0 = np.sqrt(e**2 + (0.012 * np.maximum(x["fsum"] * S1, 0.0)) ** 2)
        wt = np.where(good, 1.0 / (sig0**2), 0.0)
        X1 = np.c_[S1, -dS1, np.ones(60)]
        c1 = np.linalg.lstsq((X1 * wt[:, None]).T @ X1, (X1 * wt[:, None]).T @ y, rcond=None)[0]
        if c1[0] <= 0.0:
            continue
        z_s = np.where(good, (y - X1 @ c1) / sig0, 0.0)
        # Isolated cosmic-ray spike guard: compare each sample against local 5-sample median
        # (smooth companion wings span ~8-12 samples and are NOT clipped!)
        z_med = median_filter(z_s, size=5)
        cr = good & (np.abs(z_s - z_med) > 10.0)
        if int(cr.sum()) > 8:
            continue
        good2 = good & (~cr)
        if int(good2.sum()) < 38:
            continue
        chi2 = float(np.mean(z_s[good2] ** 2))
        if chi2 > 60.0:
            continue
        res_grid = np.interp(u_cal, u[good2], (y[good2] - c1[2]) / c1[0] - S1[good2], left=0.0, right=0.0)
        clean.append(
            dict(
                x,
                good=good2,
                a_init=float(c1[0]),
                du_init=float(c1[1] / c1[0]),
                bg_init=float(c1[2]),
                res_norm_grid=res_grid,
            )
        )
    if len(clean) < min_transits:
        return None
    return dict(
        sid=int(clean[0]["sid"]),
        band=band,
        rows=clean,
        spl=spl,
        dspl=dspl,
        col=float(clean[0]["col"]),
        gmag=float(clean[0]["gmag"]),
    )


def fit_calibration_model(
    train_fits: Dict[int, dict],
    disp_params: np.ndarray,
    libs: dict,
    band: str = "rp",
) -> dict:
    """Fit out-of-star instrumental calibration model on `train_fits` only."""
    cfg = BAND_CFG[band]
    u_cal = cfg["u_cal"]
    X_tr, Y_sh, Y_du = [], [], []
    for st in train_fits.values():
        for x in st["rows"]:
            X_tr.append(feature_vector(x, cfg["early_cut_day"]))
            Y_sh.append(x["res_norm_grid"])
            Y_du.append(x["du_init"])
    X_tr = np.asarray(X_tr, dtype=np.float64)
    Y_sh = np.asarray(Y_sh, dtype=np.float64)
    Y_du = np.asarray(Y_du, dtype=np.float64)

    G = X_tr.T @ X_tr + 1e-2 * np.eye(X_tr.shape[1])
    beta_sh = np.linalg.solve(G, X_tr.T @ Y_sh)
    beta_du = np.linalg.solve(G, X_tr.T @ Y_du)
    res_du = Y_du - X_tr @ beta_du
    sig_du = float(1.4826 * np.median(np.abs(res_du - np.median(res_du))))

    # Measure empirical lag-1 AR(1) correlation and global variance inflation kappa
    za_list, zb_list, z_all_list = [], [], []
    for st in train_fits.values():
        spl, dspl = st["spl"], st["dspl"]
        for x in st["rows"]:
            fv = feature_vector(x, cfg["early_cut_day"])
            u, y, e, good = x["u"], x["y"], x["e"], x["good"]
            S1 = spl(u) + np.interp(u, u_cal, fv @ beta_sh, left=0.0, right=0.0)
            dS1 = dspl(u)
            fl = cfg["floor_early"] if x["t"] < cfg["early_cut_day"] else cfg["floor_late"]
            sig_k = np.sqrt((cfg["phot_scale"] * e) ** 2 + (fl * np.maximum(x["a_init"] * S1, 0.0)) ** 2)
            wt = np.where(good, 1.0 / (sig_k**2), 0.0)
            Z = np.c_[S1, -dS1, np.ones(60)]
            c = np.linalg.lstsq((Z * wt[:, None]).T @ Z, (Z * wt[:, None]).T @ y, rcond=None)[0]
            zk = (y - Z @ c) / sig_k
            ok_pair = good[:-1] & good[1:]
            za_list.append(np.clip(zk[:-1][ok_pair], -5.0, 5.0))
            zb_list.append(np.clip(zk[1:][ok_pair], -5.0, 5.0))
            z_all_list.append(zk[good])
    za = np.concatenate(za_list)
    zb = np.concatenate(zb_list)
    rho1 = float(np.clip(np.corrcoef(za, zb)[0, 1], 0.0, 0.45))
    z_all = np.concatenate(z_all_list)
    kappa = float(1.4826 * np.median(np.abs(z_all - np.median(z_all))))

    s2_lut = build_btsettl_lut(cfg["canonical_teff"], disp_params, libs, band)
    return dict(
        band=band,
        disp_params=np.asarray(disp_params, dtype=np.float64),
        u_cal=u_cal.copy(),
        beta_sh=beta_sh,
        beta_du=beta_du,
        sig_du=sig_du,
        rho1=rho1,
        kappa=kappa,
        s2_lut=s2_lut,
        canonical_teff=float(cfg["canonical_teff"]),
        n_cal_stars=len(train_fits),
        n_cal_transits=len(X_tr),
    )


# ---------------------------------------------------------------------------
# Precomputed Star Workspace & Fast Matched-Filter Scoring (Path or 2D Map)
# ---------------------------------------------------------------------------
def build_star_workspace(star_fit: dict, cal_model: dict, mode: str = "shape") -> dict:
    """Precompute per-transit precision matrices R_t and weighted residuals wres_t."""
    assert mode in ("shape", "anchored")
    band = cal_model["band"]
    cfg = BAND_CFG[band]
    rows = star_fit["rows"]
    spl, dspl = star_fit["spl"], star_fit["dspl"]
    u_cal = cal_model["u_cal"]
    beta_sh, beta_du = cal_model["beta_sh"], cal_model["beta_du"]
    sig_du, rho1, kappa = cal_model["sig_du"], cal_model["rho1"], cal_model["kappa"]
    C_ar1 = rho1 ** np.abs(IDX60[:, None] - IDX60[None, :])

    n_tr = len(rows)
    wres_arr = np.zeros((n_tr, 60), dtype=np.float64)
    R_arr = np.zeros((n_tr, 60, 60), dtype=np.float64)
    u_arr = np.zeros((n_tr, 60), dtype=np.float64)
    a_arr = np.zeros(n_tr, dtype=np.float64)
    psi_arr = np.zeros(n_tr, dtype=np.float64)
    dw_arr = np.zeros(n_tr, dtype=np.float64)
    dupix_arr = np.zeros(n_tr, dtype=np.float64)
    z_ac_arr = np.zeros(n_tr, dtype=np.float64)
    t_arr = np.zeros(n_tr, dtype=np.float64)
    chi_arr = np.zeros(n_tr, dtype=np.float64)

    for i, x in enumerate(rows):
        fv = feature_vector(x, cfg["early_cut_day"])
        cal_du = float(fv @ beta_du)
        u, y, e, good = x["u"], x["y"], x["e"], x["good"]
        u_eff = u - cal_du if mode == "anchored" else u
        S1 = spl(u_eff) + np.interp(u, u_cal, fv @ beta_sh, left=0.0, right=0.0)
        dS1 = dspl(u_eff)
        fl = cfg["floor_early"] if x["t"] < cfg["early_cut_day"] else cfg["floor_late"]
        sig_k = kappa * np.sqrt((cfg["phot_scale"] * e) ** 2 + (fl * np.maximum(x["a_init"] * S1, 0.0)) ** 2)

        gi = np.flatnonzero(good)
        sg = sig_k[gi]
        Cov = (sg[:, None] * sg[None, :]) * C_ar1[np.ix_(gi, gi)]
        if mode == "anchored":
            vg = x["a_init"] * sig_du * dS1[gi]
            Cov = Cov + np.outer(vg, vg)
        Wg = np.linalg.inv(Cov)
        Zg = np.c_[S1[gi], -dS1[gi], np.ones(len(gi))] if mode == "shape" else np.c_[S1[gi], np.ones(len(gi))]
        WZg = Wg @ Zg
        Rg = Wg - WZg @ np.linalg.solve(Zg.T @ WZg, WZg.T)

        R_full = np.zeros((60, 60), dtype=np.float64)
        R_full[np.ix_(gi, gi)] = Rg
        wres = R_full @ y
        chi_arr[i] = float(np.dot(y[gi], wres[gi])) / max(len(gi) - Zg.shape[1], 1)

        wres_arr[i] = wres
        R_arr[i] = R_full
        u_arr[i] = u_eff
        a_arr[i] = x["a_init"]
        psi_arr[i] = math.radians(x["psi"])
        dw_arr[i] = x["dw"]
        dupix_arr[i] = x["du_pix"]
        z_ac_arr[i] = x["acce"] * AC_PIXEL_MAS
        t_arr[i] = x["t"]

    half = (t_arr > np.median(t_arr)).astype(np.int8)
    return dict(
        sid=star_fit["sid"],
        band=band,
        mode=mode,
        n_tr=n_tr,
        wres=wres_arr,
        R=R_arr,
        u=u_arr,
        a=a_arr,
        psi=psi_arr,
        dw=dw_arr,
        dupix=dupix_arr,
        z_ac=z_ac_arr,
        t=t_arr,
        half=half,
        chi_med=float(np.median(chi_arr)),
        s2_lut=cal_model["s2_lut"],
        col=star_fit["col"],
        gmag=star_fit["gmag"],
    )


def _ac_throughput_ratio(z_ac: np.ndarray, ac_off: np.ndarray, ac_sigma: float = 200.0) -> np.ndarray:
    num = ndtr((AC_HALF_WIDTH_MAS - (z_ac + ac_off)) / ac_sigma) - ndtr((-AC_HALF_WIDTH_MAS - (z_ac + ac_off)) / ac_sigma)
    den = ndtr((AC_HALF_WIDTH_MAS - z_ac) / ac_sigma) - ndtr((-AC_HALF_WIDTH_MAS - z_ac) / ac_sigma)
    return num / np.maximum(den, 1e-6)


def _reduce_transit_scores(a_k: np.ndarray, b_k: np.ndarray, half: np.ndarray) -> dict:
    """Compute both between-star (model) and stellar-noise (empirical sandwich) scores."""
    n_tr = len(a_k)
    A = float(np.sum(a_k))
    B = float(max(np.sum(b_k), 1e-24))
    r_hat = A / B
    u_t = a_k - r_hat * b_k
    V_emp = float((n_tr / max(n_tr - 1, 1)) * np.sum(u_t**2))
    V_use = max(B, V_emp, 1e-24)

    zm = A / math.sqrt(B)
    ze = A / math.sqrt(V_use)

    def half_stats(mask: np.ndarray) -> Tuple[float, float]:
        nh = int(mask.sum())
        if nh < 3:
            return 0.0, 0.0
        Ah = float(np.sum(a_k[mask]))
        Bh = float(max(np.sum(b_k[mask]), 1e-24))
        rh = Ah / Bh
        Vh = float((nh / max(nh - 1, 1)) * np.sum((a_k[mask] - rh * b_k[mask]) ** 2))
        return Ah / math.sqrt(Bh), Ah / math.sqrt(max(Bh, Vh, 1e-24))

    z0m, z0e = half_stats(half == 0)
    z1m, z1e = half_stats(half == 1)

    return dict(
        z_model=zm,
        z_emp=ze,
        z_early_model=z0m,
        z_late_model=z1m,
        z_early_emp=z0e,
        z_late_emp=z1e,
        r_hat=r_hat,
        r_err_model=1.0 / math.sqrt(B),
        r_err_emp=math.sqrt(V_use) / B,
        A=A,
        B=B,
        V_emp=V_emp,
    )


def score_workspace_path(
    ws: dict,
    rho_mas: np.ndarray | float,
    pa_deg: np.ndarray | float,
    ac_sigma: float = 200.0,
) -> dict:
    """Evaluate matched-filter score along a fixed offset or time-varying orbital track."""
    rho_a = np.broadcast_to(np.asarray(rho_mas, dtype=np.float64), (ws["n_tr"],))
    pa_a = np.deg2rad(np.broadcast_to(np.asarray(pa_deg, dtype=np.float64), (ws["n_tr"],)))
    ang = ws["psi"] - pa_a
    du = ws["dupix"] * (rho_a * np.cos(ang)) / ws["dw"]
    ac_off = rho_a * np.sin(ang)
    t_ac = _ac_throughput_ratio(ws["z_ac"], ac_off, ac_sigma=ac_sigma)

    # Mean companion profile absorbed into S1(u) across this star's transits
    m_bar_grid = np.mean(t_ac[:, None] * eval_lut(ws["s2_lut"], U_MEAN_GRID[None, :] - du[:, None]), axis=0)
    m_bar = np.interp(ws["u"], U_MEAN_GRID, m_bar_grid)
    p = ws["a"][:, None] * (t_ac[:, None] * eval_lut(ws["s2_lut"], ws["u"] - du[:, None]) - m_bar)

    a_k = np.einsum("ti,ti->t", p, ws["wres"])
    b_k = np.maximum(np.einsum("ti,tij,tj->t", p, ws["R"], p), 0.0)
    out = _reduce_transit_scores(a_k, b_k, ws["half"])
    out["n_tr"] = ws["n_tr"]
    out["chi_med"] = ws["chi_med"]
    return out


def score_workspace_map(
    ws: dict,
    rhos: np.ndarray = DEFAULT_RHOS,
    pas: np.ndarray = DEFAULT_PAS,
    ac_sigma: float = 200.0,
) -> pd.DataFrame:
    """Evaluate 2D (rho, PA) matched-filter score map."""
    RR = np.repeat(rhos, len(pas))
    PP = np.tile(pas, len(rhos))
    rows = []
    for k in range(len(RR)):
        res = score_workspace_path(ws, RR[k], PP[k], ac_sigma=ac_sigma)
        res["rho"] = float(RR[k])
        res["pa"] = float(PP[k])
        rows.append(res)
    return pd.DataFrame(rows)


def summarize_map(map_df: pd.DataFrame, ws: dict, thr_emp: float = 4.5, half_thr_emp: float = 2.0) -> dict:
    """Summarize positive/negative extremes and two-half consistent peaks of a 2D map."""
    ze = map_df["z_emp"].to_numpy()
    zm = map_df["z_model"].to_numpy()
    e0e = map_df["z_early_emp"].to_numpy()
    e1e = map_df["z_late_emp"].to_numpy()
    e0m = map_df["z_early_model"].to_numpy()
    e1m = map_df["z_late_model"].to_numpy()

    ip_e, in_e = int(np.argmax(ze)), int(np.argmin(ze))
    pos_mask_e = (e0e >= half_thr_emp) & (e1e >= half_thr_emp)
    neg_mask_e = (e0e <= -half_thr_emp) & (e1e <= -half_thr_emp)
    pos_cons_e = float(np.max(np.where(pos_mask_e, ze, 0.0)))
    neg_cons_e = float(np.min(np.where(neg_mask_e, ze, 0.0)))

    pos_mask_m = (e0m >= half_thr_emp) & (e1m >= half_thr_emp)
    neg_mask_m = (e0m <= -half_thr_emp) & (e1m <= -half_thr_emp)
    pos_cons_m = float(np.max(np.where(pos_mask_m, zm, 0.0)))
    neg_cons_m = float(np.min(np.where(neg_mask_m, zm, 0.0)))

    return dict(
        sid=ws["sid"],
        n_tr=ws["n_tr"],
        gmag=ws["gmag"],
        col=ws["col"],
        chi_med=ws["chi_med"],
        max_z_emp=float(ze[ip_e]),
        min_z_emp=float(ze[in_e]),
        med_z_emp=float(np.median(ze)),
        std_z_emp=float(np.std(ze)),
        rho_max_emp=float(map_df["rho"].iloc[ip_e]),
        pa_max_emp=float(map_df["pa"].iloc[ip_e]),
        pos_cons_emp=pos_cons_e,
        neg_cons_emp=neg_cons_e,
        pass_pos_emp=bool(pos_cons_e >= thr_emp),
        pass_neg_emp=bool(neg_cons_e <= -thr_emp),
        max_z_model=float(zm.max()),
        min_z_model=float(zm.min()),
        std_z_model=float(np.std(zm)),
        pos_cons_model=pos_cons_m,
        neg_cons_model=neg_cons_m,
    )


# ---------------------------------------------------------------------------
# Realistic Non-Linear Raw-Flux Companion Injection (Static or Orbital Track)
# ---------------------------------------------------------------------------
def inject_companion_raw(
    raw_rows: List[dict],
    base_fit: dict,
    disp_params: Sequence[float],
    libs: dict,
    rho_mas: np.ndarray | float,
    pa_deg: np.ndarray | float,
    dG: float,
    band: str = "rp",
    sign: int = +1,
    astrom_pull: str = "none",
    template_source: str = "btsettl",
    age_gyr: float = 5.0,
    contrast_variant: str = "nom",
    ac_sigma: float = 200.0,
    photpipe_mask_sigma: Optional[float] = None,
    rng: Optional[np.random.Generator] = None,
) -> List[dict]:
    """Inject a physical coeval companion into raw transit spectra BEFORE S1 fitting.

    Parameters
    ----------
    sign : {+1, -1}
        +1 adds the physical companion perturbation (conserving total flux);
        -1 subtracts the exact same perturbation for negative-control calibration.
    astrom_pull : {'none', 'resolved', 'full'}
        Models Gaia 5-parameter G-band astrometric photocenter absorption:
        primary reference shifted by -alpha_G * du, companion by +(1 - alpha_G) * du.
    template_source : {'btsettl', 'pyhammer'}
        Spectral template library used for the injected companion.
    photpipe_mask_sigma : float or None
        If set (e.g. 4.0), simulates PhotPipe outlier masking by masking any
        sample where the injected companion adds > photpipe_mask_sigma * e_k.
    """
    assert sign in (+1, -1)
    assert astrom_pull in ("none", "resolved", "full")
    props = coeval_companion_props(
        dG, libs, host_bprp=raw_rows[0]["col"], age_gyr=age_gyr, variant=contrast_variant
    )
    r_band = props["rRP"] if band == "rp" else props["rBP"]
    r_G = props["rG"]

    if template_source == "btsettl":
        s2_lut = build_btsettl_lut(props["teff2"], disp_params, libs, band)
    elif template_source == "pyhammer":
        s2_lut = build_pyhammer_lut(props["spt"], disp_params, libs, band)
    else:
        raise ValueError(f"Unknown template_source: {template_source}")

    cfg = BAND_CFG[band]
    spl_base = base_fit["spl"]
    n_tr = len(raw_rows)
    rho_a = np.broadcast_to(np.asarray(rho_mas, dtype=np.float64), (n_tr,))
    pa_a = np.deg2rad(np.broadcast_to(np.asarray(pa_deg, dtype=np.float64), (n_tr,)))

    out: List[dict] = []
    for i, x in enumerate(raw_rows):
        rho_i = float(rho_a[i])
        ang = math.radians(x["psi"]) - float(pa_a[i])
        du = x["du_pix"] * (rho_i * math.cos(ang)) / x["dw"]
        ac_off = rho_i * math.sin(ang)
        z_ac = x["acce"] * AC_PIXEL_MAS
        t_ac = float(_ac_throughput_ratio(np.array([z_ac]), np.array([ac_off]), ac_sigma=ac_sigma)[0])

        if astrom_pull == "none":
            alpha_G = 0.0
        elif astrom_pull == "resolved":
            alpha_G = (r_G / (1.0 + r_G)) * math.exp(-0.5 * (rho_i / 180.0) ** 2)
        else:
            alpha_G = r_G / (1.0 + r_G)

        u = x["u"]
        s1_0 = np.maximum(spl_base(u), 0.0)
        s1_p = np.maximum(spl_base(u + alpha_G * du), 0.0) if alpha_G > 0.0 else s1_0
        s2_c = eval_lut(s2_lut, u - (1.0 - alpha_G) * du) * t_ac
        a_scale = x["fsum"]
        add = a_scale * ((s1_p + r_band * s2_c) / (1.0 + r_band) - s1_0)

        if rng is not None:
            # Retain original primary noise; add shot noise for the companion photons
            mu_c = np.clip(a_scale * (r_band / (1.0 + r_band)) * s2_c * x["du_pix"] * GAIA_TDI_EXP_S, 0.0, None)
            add = add + (rng.poisson(mu_c) - mu_c) / (GAIA_TDI_EXP_S * x["du_pix"])

        y_new = x["y"] + float(sign) * add
        good = x["good"].copy()
        if photpipe_mask_sigma is not None:
            # Simulate aggressive PhotPipe outlier clipping of companion excess
            exc = np.abs(add) / np.maximum(x["e"], 1e-6)
            good = good & (exc <= photpipe_mask_sigma)

        edge = good & ((u < cfg["c_lo"]) | (u > cfg["c_hi"]))
        bg0 = float(np.median(y_new[edge])) if int(edge.sum()) >= 4 else 0.0
        core = good & (u >= cfg["c_lo"]) & (u <= cfg["c_hi"])
        fsum_new = float(np.sum((y_new[core] - bg0) * x["du_pix"]))
        out.append(dict(x, y=y_new, good=good, fsum=max(fsum_new, 1.0), bg0=bg0))
    return out


# ---------------------------------------------------------------------------
# Frozen Model Serialization & Portable Turnkey Application Interface
# ---------------------------------------------------------------------------
def save_frozen_model(path: Path, models: Dict[str, dict], thresholds: dict, metadata: dict) -> None:
    """Save sealed calibration models (RP + BP) and thresholds into a single NPZ."""
    arrays = {}
    meta_json = dict(metadata=metadata, thresholds=thresholds, bands={})
    for band, mod in models.items():
        arrays[f"{band}_disp_params"] = mod["disp_params"]
        arrays[f"{band}_u_cal"] = mod["u_cal"]
        arrays[f"{band}_beta_sh"] = mod["beta_sh"]
        arrays[f"{band}_beta_du"] = mod["beta_du"]
        arrays[f"{band}_s2_lut"] = mod["s2_lut"]
        meta_json["bands"][band] = dict(
            sig_du=float(mod["sig_du"]),
            rho1=float(mod["rho1"]),
            kappa=float(mod["kappa"]),
            canonical_teff=float(mod["canonical_teff"]),
            n_cal_stars=int(mod["n_cal_stars"]),
            n_cal_transits=int(mod["n_cal_transits"]),
        )
    arrays["meta_json"] = np.frombuffer(json.dumps(meta_json, sort_keys=True).encode("utf-8"), dtype=np.uint8)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **arrays)


def load_frozen_model(path: Path) -> Tuple[Dict[str, dict], dict, dict]:
    """Load sealed calibration models, thresholds, and provenance metadata."""
    z = np.load(path, allow_pickle=False)
    meta_json = json.loads(z["meta_json"].tobytes().decode("utf-8"))
    models = {}
    for band, bmeta in meta_json["bands"].items():
        models[band] = dict(
            band=band,
            disp_params=z[f"{band}_disp_params"].astype(np.float64),
            u_cal=z[f"{band}_u_cal"].astype(np.float64),
            beta_sh=z[f"{band}_beta_sh"].astype(np.float64),
            beta_du=z[f"{band}_beta_du"].astype(np.float64),
            s2_lut=z[f"{band}_s2_lut"].astype(np.float64),
            sig_du=float(bmeta["sig_du"]),
            rho1=float(bmeta["rho1"]),
            kappa=float(bmeta["kappa"]),
            canonical_teff=float(bmeta["canonical_teff"]),
            n_cal_stars=int(bmeta["n_cal_stars"]),
            n_cal_transits=int(bmeta["n_cal_transits"]),
        )
    return models, meta_json["thresholds"], meta_json["metadata"]


def apply_frozen_detector(
    model_path: Path,
    xp_df: pd.DataFrame,
    im_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    modes: Sequence[str] = ("shape", "anchored"),
    bands: Sequence[str] = ("rp", "bp"),
    rhos: np.ndarray = DEFAULT_RHOS,
    pas: np.ndarray = DEFAULT_PAS,
    trajectories: Optional[Dict[int, List[dict]]] = None,
) -> dict:
    """Turnkey reproducible interface to run the sealed detector on any dataset.

    Parameters
    ----------
    model_path : Path
        Path to `frozen_xp_model.npz` (caller should verify its SHA-256 first).
    xp_df, im_df, meta_df : DataFrames
        Gaia DR4 `XpEpochSpectrum`, `EpochImage`, and source metadata (`bp_rp`,
        `phot_g_mean_mag`, indexed by `source_id`).
    trajectories : optional dict mapping source_id -> list of dicts
        Each trajectory dict has `name`, `rho_fn(t_days)` and `pa_fn(t_days)`
        (or pre-evaluated arrays aligned with transit timestamps).
    """
    models, thresholds, model_meta = load_frozen_model(model_path)
    results = dict(
        model_sha256=sha256_file(model_path),
        thresholds=thresholds,
        maps={},
        paths={},
    )
    for band in bands:
        raw_by_star = extract_star_transits(xp_df, im_df, meta_df, band=band)
        for mode in modes:
            key = f"{band}_{mode}"
            map_summaries = []
            path_rows = []
            thr_2d = thresholds.get(key, {}).get("map_z_emp", 4.5)
            half_2d = thresholds.get(key, {}).get("map_half_emp", 2.0)
            for sid, raw_rows in sorted(raw_by_star.items()):
                sfit = prepare_star(raw_rows, band=band)
                if sfit is None:
                    continue
                ws = build_star_workspace(sfit, models[band], mode=mode)
                mdf = score_workspace_map(ws, rhos=rhos, pas=pas)
                map_summaries.append(summarize_map(mdf, ws, thr_emp=thr_2d, half_thr_emp=half_2d))
                if trajectories and sid in trajectories:
                    for tr in trajectories[sid]:
                        r_t = tr["rho_fn"](ws["t"]) if callable(tr.get("rho_fn")) else tr["rho"]
                        p_t = tr["pa_fn"](ws["t"]) if callable(tr.get("pa_fn")) else tr["pa"]
                        sc = score_workspace_path(ws, r_t, p_t)
                        sc.update(sid=sid, track=tr["name"])
                        path_rows.append(sc)
            results["maps"][key] = pd.DataFrame(map_summaries)
            if path_rows:
                results["paths"][key] = pd.DataFrame(path_rows)
    return results
