"""Portable, unmodified-TRICERATOPS K2 statistical validation harness for
EPIC 211904757 / TIC 175264879 / Gaia DR4 660995883467817472.

Design & integrity rules:
- Uses the unmodified installed `triceratops` package (mission='K2').
- Loads ONLY local hash-verified K2 C5, C16, C18 files via k2_inputs.py.
- Uses ONLY static public catalog tables (TIC, Gaia DR3/DR4, 2MASS) and genuine
  true-pointing TRILEGAL v1.6 (plus documented Gaia DR3 empirical background).
- Never drops competing scenarios (drop_scenario=[]).
- Never uses inferred or hand-assumed contrast curves (contrast_curve_file=None).
- Fails closed on missing background populations, missing stellar parameters, or
  degenerate log-evidences.
"""

from __future__ import annotations

import copy
import hashlib
import resource
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import astropy.units as u
import numpy as np
import pandas as pd
from astroquery.mast import Catalogs
from scipy.special import logsumexp
import triceratops.triceratops as tr

from k2_inputs import (
    DEPTH_NOMINAL,
    EXPTIME_K2_LC_D,
    PERIOD_JOINT_D,
    PreparedLightCurve,
    load_aperture_geometry,
)

EPIC_ID = 211904757
TIC_ID = 175264879
TARGET_RA_20175_DEG = 130.14671082072243
TARGET_DEC_20175_DEG = 18.796492301973693
TARGET_RA_J2000_DEG = 130.14646388708
TARGET_DEC_J2000_DEG = 18.79694060201

TARGET_SCENARIOS = [
    "TP", "EB", "EBx2P",
    "PTP", "PEB", "PEBx2P",
    "STP", "SEB", "SEBx2P",
    "DTP", "DEB", "DEBx2P",
    "BTP", "BEB", "BEBx2P",
]


def peak_rss_mb() -> float:
    """Return process peak RSS in MB (macOS ru_maxrss is in bytes)."""
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return rss / (1024.0 * 1024.0)
    return rss / 1024.0


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ensure_tic_catalog(scratch_dir: Path, search_radius_pix: int = 15) -> Path:
    """Fetch (once) and cache static TIC catalog within search_radius_pix * 4 arcsec."""
    radius_arcsec = int(search_radius_pix * 4)
    out = scratch_dir / f"tic_{radius_arcsec}arcsec.csv"
    if not out.exists():
        df = Catalogs.query_object(
            f"TIC{TIC_ID}", radius=radius_arcsec * u.arcsec, catalog="TIC"
        )
        cols = [
            "ID", "Tmag", "Vmag", "GAIAmag", "gaiabp", "gaiarp",
            "Jmag", "Hmag", "Kmag", "ebv",
            "ra", "dec", "mass", "rad", "Teff", "logg", "plx",
            "disposition", "duplicate_id",
        ]
        df[cols].to_pandas().to_csv(out, index=False)
    return out


def make_circular_aperture(
    root: Path,
    camp: int,
    radius_pix: float,
    use_epoch_20175: bool = False,
) -> np.ndarray:
    """Build circular pixel aperture of given radius centered on target WCS position."""
    geom = load_aperture_geometry(root, camp)
    ra_c = TARGET_RA_20175_DEG if use_epoch_20175 else TARGET_RA_J2000_DEG
    dec_c = TARGET_DEC_20175_DEG if use_epoch_20175 else TARGET_DEC_J2000_DEG
    px, py = geom["wcs"].all_world2pix(ra_c, dec_c, 0)
    cx = geom["col0"] + float(px)
    cy = geom["row0"] + float(py)
    pad = int(np.ceil(radius_pix)) + 2
    cols = np.arange(int(np.floor(cx)) - pad, int(np.ceil(cx)) + pad + 1)
    rows = np.arange(int(np.floor(cy)) - pad, int(np.ceil(cy)) + pad + 1)
    cc, rr = np.meshgrid(cols, rows)
    dist = np.hypot(cc - cx, rr - cy)
    sel = dist <= radius_pix
    return np.column_stack([cc[sel], rr[sel]])


def build_k2_target(
    root: Path,
    scratch_dir: Path,
    bg_csv: Path,
    campaigns: Sequence[int] = (5, 16, 18),
    search_radius_pix: int = 15,
    stellar_overrides: Optional[Dict[str, float]] = None,
    propagate_target_epoch_20175: bool = False,
) -> Tuple[tr.target, List[np.ndarray], Dict[str, Any]]:
    """Build a genuine unmodified triceratops.target for K2 using local aperture HDUs.

    Passes sectors=np.array([]) to tr.target.__init__ so TRICERATOPS does NOT
    contact MAST to download new light curves/TPFs, then injects the exact local
    hash-verified K2 C5/C16/C18 APERTURE HDU WCS and optimal aperture masks
    using the identical coordinate math as triceratops.py lines 223-254.
    """
    if not bg_csv.exists():
        raise FileNotFoundError(f"Fail-closed: missing background population file {bg_csv}")

    ensure_tic_catalog(scratch_dir, search_radius_pix=search_radius_pix)

    target = tr.target(
        ID=EPIC_ID,
        sectors=np.array([], dtype=int),
        search_radius=search_radius_pix,
        mission="K2",
        trilegal_fname=str(bg_csv),
        ra=TARGET_RA_20175_DEG,
        dec=TARGET_DEC_20175_DEG,
        estimate_missing_params=True,
    )

    if str(target.stars["ID"].values[0]) != str(TIC_ID):
        raise RuntimeError(
            f"Fail-closed: target row 0 is {target.stars['ID'].values[0]}, expected {TIC_ID}"
        )

    if propagate_target_epoch_20175:
        target.update_star(TIC_ID, "ra", TARGET_RA_20175_DEG)
        target.update_star(TIC_ID, "dec", TARGET_DEC_20175_DEG)

    if stellar_overrides:
        for param, val in stellar_overrides.items():
            target.update_star(TIC_ID, param, val)

    ap_meta: Dict[str, Any] = {}
    TESS_images = []
    col0s, row0s, pix_coords, opt_apertures = [], [], [], []
    ra_arr = target.stars["ra"].values
    dec_arr = target.stars["dec"].values

    for camp in campaigns:
        geom = load_aperture_geometry(root, camp)
        ap_meta[f"C{camp}"] = {
            "rel_path": geom["rel_path"],
            "sha256": geom["sha256"],
            "npix_opt": int(len(geom["opt_aperture"])),
            "crowdsap": geom["crowdsap"],
            "flfrcsap": geom["flfrcsap"],
            "timedel": geom["timedel"],
            "kepmag": geom["kepmag"],
            "npix_full_stamp": int(len(geom["full_stamp_aperture"])),
        }
        img = geom["stamp_image"]
        n_rows_before = max(0, (target.N_pix - img.shape[0]) // 2)
        n_rows_after = max(0, (target.N_pix - img.shape[0]) - n_rows_before)
        n_cols_before = max(0, (target.N_pix - img.shape[1]) // 2)
        n_cols_after = max(0, (target.N_pix - img.shape[1]) - n_cols_before)
        padded = np.pad(
            img,
            ((n_rows_before, n_rows_after), (n_cols_before, n_cols_after)),
            mode="constant",
            constant_values=np.nan,
        )
        TESS_images.append(padded)
        col0 = geom["col0"] - n_cols_before
        row0 = geom["row0"] - n_rows_before
        col0s.append(col0)
        row0s.append(row0)

        wcs = geom["wcs"]
        pc = np.zeros((len(ra_arr), 2), dtype=float)
        for i in range(len(ra_arr)):
            px, py = wcs.all_world2pix(ra_arr[i], dec_arr[i], 0)
            pc[i, 0] = col0 + float(px) + n_cols_before
            pc[i, 1] = row0 + float(py) + n_rows_before
        pix_coords.append(pc)
        opt_apertures.append(geom["opt_aperture"])

    target.sectors = np.array(campaigns, dtype=int)
    target.TESS_images = TESS_images
    target.col0s = col0s
    target.row0s = row0s
    target.pix_coords = pix_coords

    return target, opt_apertures, ap_meta


def pool_all_scenarios(
    lnz_rows: List[Dict[str, float]],
) -> Dict[str, Any]:
    """Unbiased pooled probabilities across K independent equal-N MC runs.

    Handles both the 15 target scenarios AND any active nearby-star scenarios
    keyed as '<ID>:<scenario>'.
    """
    K = len(lnz_rows)
    all_keys: List[str] = []
    for r in lnz_rows:
        for k in r.keys():
            if k not in all_keys:
                all_keys.append(k)

    pooled_lnz: Dict[str, float] = {}
    for k in all_keys:
        vals = np.array([r.get(k, -np.inf) for r in lnz_rows], dtype=float)
        finite = vals[np.isfinite(vals)]
        if len(finite) == 0:
            pooled_lnz[k] = -np.inf
        else:
            pooled_lnz[k] = float(logsumexp(finite) - np.log(K))

    arr = np.array([pooled_lnz[k] for k in all_keys], dtype=float)
    lse = float(logsumexp(arr))
    probs = np.exp(arr - lse)
    prob_map = {k: float(p) for k, p in zip(all_keys, probs)}

    p_tp = prob_map.get(f"{TIC_ID}:TP", 0.0)
    p_ptp = prob_map.get(f"{TIC_ID}:PTP", 0.0)
    p_dtp = prob_map.get(f"{TIC_ID}:DTP", 0.0)
    p_tp_total = p_tp + p_ptp + p_dtp
    fpp = float(1.0 - p_tp_total)
    nfpp = float(sum(p for k, p in prob_map.items() if not k.startswith(f"{TIC_ID}:")))

    out: Dict[str, Any] = {
        "FPP": fpp,
        "NFPP": nfpp,
        "P_TP_total": float(p_tp_total),
        "pooled_lnZ": pooled_lnz,
        "pooled_probs": prob_map,
    }
    for s in TARGET_SCENARIOS:
        out[f"P_{s}"] = prob_map.get(f"{TIC_ID}:{s}", 0.0)
    return out


def jackknife_fpp(lnz_rows: List[Dict[str, float]]) -> Dict[str, float]:
    K = len(lnz_rows)
    full = pool_all_scenarios(lnz_rows)
    if K < 2:
        return {
            "pooled_FPP": full["FPP"],
            "jackknife_se_FPP": np.nan,
            "pooled_NFPP": full["NFPP"],
            "jackknife_se_NFPP": np.nan,
            "jk_min_FPP": full["FPP"],
            "jk_max_FPP": full["FPP"],
        }
    jk_fpp, jk_nfpp = [], []
    for i in range(K):
        sub = [r for j, r in enumerate(lnz_rows) if j != i]
        p = pool_all_scenarios(sub)
        jk_fpp.append(p["FPP"])
        jk_nfpp.append(p["NFPP"])
    arr_f = np.array(jk_fpp, dtype=float)
    arr_n = np.array(jk_nfpp, dtype=float)
    se_f = float(np.sqrt((K - 1) / K * np.sum((arr_f - np.mean(arr_f)) ** 2)))
    se_n = float(np.sqrt((K - 1) / K * np.sum((arr_n - np.mean(arr_n)) ** 2)))
    return {
        "pooled_FPP": full["FPP"],
        "jackknife_se_FPP": se_f,
        "pooled_NFPP": full["NFPP"],
        "jackknife_se_NFPP": se_n,
        "jk_min_FPP": float(np.min(arr_f)),
        "jk_max_FPP": float(np.max(arr_f)),
    }


def run_single_triceratops(
    base_target: tr.target,
    apertures: List[np.ndarray],
    lc: PreparedLightCurve,
    sigma_flux: float,
    tdepth: float = DEPTH_NOMINAL,
    period_d: Optional[float] = None,
    N: int = 50000,
    seed: int = 42,
    dilution_corrected: bool = True,
    flatpriors: bool = False,
    exptime: float = EXPTIME_K2_LC_D,
    nsamples: int = 20,
    parallel: bool = False,
    stellar_overrides: Optional[Dict[str, float]] = None,
    bg_csv: Optional[Path] = None,
    run_label: str = "",
) -> Dict[str, Any]:
    """Run unmodified TRICERATOPS calc_depths + calc_probs and return structured summary."""
    t = copy.deepcopy(base_target)
    if bg_csv is not None:
        if not bg_csv.exists():
            raise FileNotFoundError(f"Fail-closed: missing background file {bg_csv}")
        t.trilegal_fname = str(bg_csv)
    if stellar_overrides:
        for k, v in stellar_overrides.items():
            t.update_star(TIC_ID, k, v)

    row0 = t.stars.iloc[0]
    for req in ("mass", "rad", "Teff", "plx", "Tmag"):
        if not np.isfinite(float(row0[req])):
            raise ValueError(f"Fail-closed: target missing {req}")

    t.calc_depths(
        tdepth=float(tdepth),
        all_ap_pixels=apertures,
        dilution_corrected=dilution_corrected,
    )

    p_orb = float(lc.period_d if period_d is None else period_d)
    t0 = time.monotonic()
    np.random.seed(int(seed))
    t.calc_probs(
        time=lc.time_from_mid_d,
        flux_0=lc.flux,
        flux_err_0=float(sigma_flux),
        P_orb=p_orb,
        contrast_curve_file=None,  # NEVER infer contrast curves
        N=int(N),
        parallel=parallel,
        drop_scenario=[],          # NEVER drop competing scenarios
        verbose=0,
        flatpriors=flatpriors,
        exptime=float(exptime),
        nsamples=int(nsamples),
        dilution_corrected=dilution_corrected,
    )
    elapsed = time.monotonic() - t0

    if getattr(t, "FPP_degenerate", False):
        raise RuntimeError(f"Fail-closed: FPP_degenerate=True for run {run_label}")

    probs_df = t.probs.copy()
    probs_df["lnZ"] = t.lnZ
    probs_df["u1"] = t.u1
    probs_df["u2"] = t.u2

    all_lnZ: Dict[str, float] = {}
    scen_probs: Dict[str, float] = {}
    scen_lnZ: Dict[str, float] = {}
    for _, r in probs_df.iterrows():
        sid = int(r["ID"])
        sc = str(r["scenario"])
        all_lnZ[f"{sid}:{sc}"] = float(r["lnZ"])
        if sid == TIC_ID:
            scen_probs[sc] = float(r["prob"])
            scen_lnZ[sc] = float(r["lnZ"])

    bg_scenarios = ["DTP", "DEB", "DEBx2P", "BTP", "BEB", "BEBx2P"]
    if all(not np.isfinite(scen_lnZ.get(s, -np.inf)) for s in bg_scenarios):
        raise RuntimeError(f"Fail-closed: all background scenarios have non-finite lnZ in {run_label}")

    nearby_active = t.stars.iloc[1:][t.stars.iloc[1:]["tdepth"] > 0]
    nearby_ids = ",".join(str(x) for x in nearby_active["ID"].values)

    return {
        "run_label": run_label,
        "lc_label": lc.label,
        "bg_file": Path(t.trilegal_fname).name,
        "N": int(N),
        "seed": int(seed),
        "sigma_ppm": float(sigma_flux * 1e6),
        "tdepth_ppm": float(tdepth * 1e6),
        "period_d": p_orb,
        "dilution_corrected": bool(dilution_corrected),
        "flatpriors": bool(flatpriors),
        "exptime_d": float(exptime),
        "nsamples": int(nsamples),
        "M_s": float(t.stars.iloc[0]["mass"]),
        "R_s": float(t.stars.iloc[0]["rad"]),
        "Teff": float(t.stars.iloc[0]["Teff"]),
        "plx": float(t.stars.iloc[0]["plx"]),
        "Tmag": float(t.stars.iloc[0]["Tmag"]),
        "target_fluxratio": float(t.stars.iloc[0]["fluxratio"]),
        "n_nearby_positive_tdepth": int(len(nearby_active)),
        "nearby_active_ids": nearby_ids,
        "FPP": float(t.FPP),
        "NFPP": float(t.NFPP),
        "P_TP_total": float(scen_probs.get("TP", 0.0) + scen_probs.get("PTP", 0.0) + scen_probs.get("DTP", 0.0)),
        "P_TP": scen_probs.get("TP", 0.0),
        "P_EB": scen_probs.get("EB", 0.0),
        "P_EBx2P": scen_probs.get("EBx2P", 0.0),
        "P_PTP": scen_probs.get("PTP", 0.0),
        "P_PEB": scen_probs.get("PEB", 0.0),
        "P_PEBx2P": scen_probs.get("PEBx2P", 0.0),
        "P_STP": scen_probs.get("STP", 0.0),
        "P_SEB": scen_probs.get("SEB", 0.0),
        "P_SEBx2P": scen_probs.get("SEBx2P", 0.0),
        "P_DTP": scen_probs.get("DTP", 0.0),
        "P_DEB": scen_probs.get("DEB", 0.0),
        "P_DEBx2P": scen_probs.get("DEBx2P", 0.0),
        "P_BTP": scen_probs.get("BTP", 0.0),
        "P_BEB": scen_probs.get("BEB", 0.0),
        "P_BEBx2P": scen_probs.get("BEBx2P", 0.0),
        "u1_target": float(probs_df.loc[0, "u1"]),
        "u2_target": float(probs_df.loc[0, "u2"]),
        "best_Rp_TP": float(probs_df.loc[0, "R_p"]),
        "best_b_TP": float(probs_df.loc[0, "b"]),
        "elapsed_s": float(elapsed),
        "peak_rss_mb": float(peak_rss_mb()),
        "all_lnZ": all_lnZ,
        "scen_lnZ": scen_lnZ,
        "probs_df": probs_df,
        "stars_df": t.stars.copy(),
    }
