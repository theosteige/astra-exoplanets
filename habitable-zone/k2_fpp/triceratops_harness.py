"""Portable, unmodified-TRICERATOPS K2 validation feasibility harness for
EPIC 212609826 / TIC 178927572.

Design & integrity rules:
- Uses the unmodified installed `triceratops` package (mission='K2').
- Loads ONLY local hash-verified K2 C6+C17 TPFs and light curves via k2_inputs.py.
- Uses ONLY static public catalog tables (TIC, Gaia DR4, 2MASS) and genuine TRILEGAL
  (or documented Gaia DR3 empirical background strictly as sensitivity).
- Never drops competing scenarios (drop_scenario=[]).
- Never uses inferred contrast curves (contrast_curve_file=None).
- Fails closed on missing background populations, missing stellar parameters, or
  degenerate log-evidences.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import resource
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astroquery.mast import Catalogs
import triceratops.triceratops as tr

from k2_inputs import (
    DEPTH_NOMINAL,
    EXPTIME_K2_LC_D,
    PERIOD_D,
    T0_BKJD,
    PreparedLightCurve,
    load_tpf_geometry,
    prepare_folded_transit_lc,
)

EPIC_ID = 212609826
TIC_ID = 178927572
TARGET_RA_DEG = 199.67332230304
TARGET_DEC_DEG = -10.3674051234982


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


def build_k2_target(
    root: Path,
    scratch_dir: Path,
    bg_csv: Path,
    campaigns: Sequence[int] = (6, 17),
    search_radius_pix: int = 15,
    stellar_overrides: Optional[Dict[str, float]] = None,
) -> Tuple[tr.target, List[np.ndarray], Dict[str, Any]]:
    """Build a genuine unmodified triceratops.target for K2 using local TPFs.

    Passes sectors=np.array([]) to tr.target.__init__ so TRICERATOPS does NOT
    contact MAST to download new light curves/TPFs, then injects the exact local
    hash-verified K2 C6/C17 TPF images, col0/row0, and WCS pixel coordinates
    using the identical math as triceratops.py lines 223-254.
    """
    if not bg_csv.exists():
        raise FileNotFoundError(f"Fail-closed: missing background population file {bg_csv}")

    # Initialize unmodified triceratops.target (queries TIC static catalog, no TPF download)
    # To avoid repeated MAST TIC hits across sensitivity runs, callers can deepcopy a base target.
    target = tr.target(
        ID=EPIC_ID,
        sectors=np.array([], dtype=int),
        search_radius=search_radius_pix,
        mission="K2",
        trilegal_fname=str(bg_csv),
        ra=TARGET_RA_DEG,
        dec=TARGET_DEC_DEG,
        estimate_missing_params=True,
    )

    # Sanity check: row 0 must be TIC 178927572
    if str(target.stars["ID"].values[0]) != str(TIC_ID):
        raise RuntimeError(
            f"Fail-closed: target row 0 is {target.stars['ID'].values[0]}, expected {TIC_ID}"
        )

    # Apply optional stellar parameter overrides (for stellar-assumption sensitivity tests)
    if stellar_overrides:
        for param, val in stellar_overrides.items():
            target.update_star(TIC_ID, param, val)

    # Populate K2 TPF geometry strictly from local hash-verified C6/C17 TPFs
    tpf_meta = {}
    TESS_images = []
    col0s, row0s, pix_coords, opt_apertures = [], [], [], []
    ra_arr = target.stars["ra"].values
    dec_arr = target.stars["dec"].values

    for camp in campaigns:
        geom = load_tpf_geometry(root, camp)
        tpf_meta[f"C{camp}"] = {
            "path": geom["path"],
            "sha256": geom["sha256"],
            "npix_opt": int(len(geom["opt_aperture"])),
            "crowdsap": geom["crowdsap"],
            "flfrcsap": geom["flfrcsap"],
            "timedel": geom["timedel"],
        }
        img = geom["mean_image"]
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

    return target, opt_apertures, tpf_meta


def run_single_triceratops(
    base_target: tr.target,
    apertures: List[np.ndarray],
    lc: PreparedLightCurve,
    sigma_flux: float,
    tdepth: float = DEPTH_NOMINAL,
    N: int = 50000,
    seed: int = 42,
    dilution_corrected: bool = True,
    flatpriors: bool = False,
    exptime: float = EXPTIME_K2_LC_D,
    nsamples: int = 20,
    parallel: bool = True,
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

    # Verify required target stellar params exist (fail closed)
    row0 = t.stars.iloc[0]
    for req in ("mass", "rad", "Teff", "plx", "Tmag"):
        if not np.isfinite(float(row0[req])):
            raise ValueError(f"Fail-closed: target missing {req}")

    t.calc_depths(
        tdepth=float(tdepth),
        all_ap_pixels=apertures,
        dilution_corrected=dilution_corrected,
    )

    t0 = time.monotonic()
    np.random.seed(int(seed))
    t.calc_probs(
        time=lc.time_from_mid_d,
        flux_0=lc.flux,
        flux_err_0=float(sigma_flux),
        P_orb=float(PERIOD_D),
        contrast_curve_file=None,  # NEVER infer contrast curves
        N=int(N),
        parallel=parallel,
        drop_scenario=[],          # NEVER drop competing hypotheses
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

    scen_probs = {
        str(r["scenario"]): float(r["prob"])
        for _, r in probs_df.iterrows()
        if int(r["ID"]) == TIC_ID
    }
    scen_lnZ = {
        str(r["scenario"]): float(r["lnZ"])
        for _, r in probs_df.iterrows()
        if int(r["ID"]) == TIC_ID
    }

    # Check that background scenarios were NOT silently skipped (-inf)
    bg_scenarios = ["DTP", "DEB", "DEBx2P", "BTP", "BEB", "BEBx2P"]
    if all(not np.isfinite(scen_lnZ.get(s, -np.inf)) for s in bg_scenarios):
        raise RuntimeError(f"Fail-closed: all background scenarios have non-finite lnZ in {run_label}")

    return {
        "run_label": run_label,
        "lc_label": lc.label,
        "bg_file": Path(t.trilegal_fname).name,
        "N": int(N),
        "seed": int(seed),
        "sigma_ppm": float(sigma_flux * 1e6),
        "tdepth_ppm": float(tdepth * 1e6),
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
        "n_nearby_positive_tdepth": int(np.sum(t.stars["tdepth"].values[1:] > 0)),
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
        "scen_lnZ": scen_lnZ,
        "probs_df": probs_df,
    }
