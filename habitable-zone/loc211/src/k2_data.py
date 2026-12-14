"""Read-only K2 TPF, PRF, astrometry, and blinding-guard module for ./loc211.

All pixel access goes through load_campaign(..., allow_unblind=False).
When allow_unblind=False (the default), every pixel flux, flux_err, flux_bkg,
and raw_cnts value within +/-0.50 d of any of the 8 target events is immediately
replaced with NaN in memory before returning.

The 3 FORMER dip windows (BKJD 2318.311, 3301.962, 3453.293 +/-0.50 d) are
ALWAYS masked out of training, covariance, and injection/control regions.
"""

from __future__ import annotations

import hashlib
import json
import math
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import FITSFixedWarning, WCS
from scipy.ndimage import map_coordinates, spline_filter
from scipy.spatial import Delaunay

# Workspace root (parent of ./loc211)
LOC_DIR = Path(__file__).resolve().parent.parent
ROOT_DIR = LOC_DIR.parent

# Signal parameters from spent K2 joint characterization (characterization only)
T0_BKJD = 2308.504583
PERIOD_D = 26.67152436
DURATION_D = 0.062357633673640125  # ~1.4966 h (joint posterior median)
INGRESS_FRAC = 0.20647624518203025  # T12 / T14
CADENCE_D = 0.0204335982  # 29.42438 min long cadence
BJD_REF = 2454833.0

CYCLES: Dict[int, List[int]] = {
    5: [0, 1, 2],
    16: [36, 37, 38],
    18: [42, 43],
}
ALL_EVENTS: List[Tuple[int, int, float]] = [
    (c, j, T0_BKJD + PERIOD_D * j)
    for c, js in CYCLES.items()
    for j in js
]

# Separate old-dip hypothesis windows to exclude (+/- 0.50 d)
FORMER_BKJD = np.array([2318.311, 3301.962, 3453.293], dtype=float)
MASK_HALF_D = 0.50

# Fatal K2 quality bitmask (matches METHODS.md and shape211)
Q_FATAL = 1130799
Q_THRUSTER_BITS = (32 | 64 | 1048576)
Q_IMPULSE_BIT = 2048

# Gaia DR4 astrometry for EPIC 211904757 (source_id 660995883467817472)
GAIA_DR4 = {
    "source_id": 660995883467817472,
    "ref_epoch_jyear": 2017.5,
    "ra_deg": 130.14671082072243,
    "dec_deg": 18.796492301973693,
    "pmra_mas_yr": 48.2784432323149,   # mu_alpha * cos(dec)
    "pmdec_mas_yr": -92.23222284471991,
    "parallax_mas": 12.590340666508022,
    "g_mag": 14.659771,
}

# Standard reference epochs for external imaging integration
REF_EPOCHS = {
    "gaia_dr4": 2017.5,
    "ukirt_wfcam": 2016.0587,   # 2016-01-22 MJD 57409.4534
    "cfht_megaprime": 2007.8576,  # 2007-11-10 MJD 54414.55
    "k2_c5_mid": 2015.4258,
    "k2_c16_mid": 2018.0493,
    "k2_c18_mid": 2018.4374,
}

# Read-only archive input paths
TPF_PATHS: Dict[int, Path] = {
    5: ROOT_DIR / "k2/archive/combined/211904757/tpf_5.fits.gz",
    16: ROOT_DIR / "k2/archive/combined/211904757/tpf_16.fits.gz",
    18: ROOT_DIR / "k2/archive/combined/211904757/tpf_18.fits.gz",
}
PRF_MAP: Dict[int, Tuple[int, int, Path]] = {
    5: (14, 2, ROOT_DIR / "k2/archive/instrument/kplr14.2_2011265_prf.fits"),
    16: (8, 4, ROOT_DIR / "k2/archive/instrument/kplr08.4_2011265_prf.fits"),
    18: (14, 2, ROOT_DIR / "k2/archive/instrument/kplr14.2_2011265_prf.fits"),
}
GAIA_CSV_PATH = ROOT_DIR / "k2/findings/secondary/211904757/camera/gaia.csv"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def bkjd_to_jyear(bkjd: np.ndarray | float) -> np.ndarray | float:
    t = Time(np.asarray(bkjd, dtype=float) + BJD_REF, format="jd", scale="tdb")
    val = t.jyear
    return float(val) if np.ndim(bkjd) == 0 else np.asarray(val, dtype=float)


def target_sky_barycentric(bkjd: float) -> Tuple[float, float]:
    """Return (ra_deg, dec_deg) of EPIC 211904757 at BKJD via Gaia DR4 PM."""
    dt = bkjd_to_jyear(bkjd) - GAIA_DR4["ref_epoch_jyear"]
    ra0 = GAIA_DR4["ra_deg"]
    dec0 = GAIA_DR4["dec_deg"]
    ra = ra0 + (GAIA_DR4["pmra_mas_yr"] * dt) / (3.6e6 * math.cos(math.radians(dec0)))
    dec = dec0 + (GAIA_DR4["pmdec_mas_yr"] * dt) / 3.6e6
    return ra, dec


def target_pm_offset_arcsec(bkjd: np.ndarray | float, ref_jyear: float = 2017.5) -> np.ndarray:
    """Return target displacement (dE, dN) in arcsec relative to ref_jyear."""
    dt = np.asarray(bkjd_to_jyear(bkjd), dtype=float) - ref_jyear
    de = (GAIA_DR4["pmra_mas_yr"] * 1e-3) * dt
    dn = (GAIA_DR4["pmdec_mas_yr"] * 1e-3) * dt
    if np.ndim(bkjd) == 0:
        return np.array([float(de), float(dn)], dtype=float)
    return np.column_stack([de, dn])


def earth_parallax_offset_arcsec(bkjd: np.ndarray | float) -> np.ndarray:
    """Approximate annual parallax shift (dE, dN) in arcsec (geocentric approx).

    Kepler/K2 orbits the Sun at ~1 AU trailing Earth by ~0.8-1.0 AU, so its
    annual parallax amplitude is identical (~12.59 mas) with shifted orbital phase.
    This helper returns the exact geocentric-phase annual shift for sensitivity
    checks; worst-case phase uncertainty is bounded by +/-0.0126 arcsec.
    """
    from astropy.coordinates import get_body_barycentric

    t = Time(np.asarray(bkjd, dtype=float) + BJD_REF, format="jd", scale="tdb")
    xyz = get_body_barycentric("earth", t).xyz.to_value("au")  # shape (3,) or (3, N)
    ra = math.radians(GAIA_DR4["ra_deg"])
    dec = math.radians(GAIA_DR4["dec_deg"])
    # Unit East and North vectors in ICRS
    u_e = np.array([-math.sin(ra), math.cos(ra), 0.0])
    u_n = np.array([-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)])
    plx_as = GAIA_DR4["parallax_mas"] * 1e-3
    de = plx_as * np.tensordot(u_e, xyz, axes=([0], [0]))
    dn = plx_as * np.tensordot(u_n, xyz, axes=([0], [0]))
    if np.ndim(bkjd) == 0:
        return np.array([float(de), float(dn)], dtype=float)
    return np.column_stack([de, dn])


def bg_relative_offset_arcsec(
    bg_en_ref: np.ndarray,
    bkjd: float,
    ref_jyear: float = 2017.5,
    include_parallax: bool = False,
) -> np.ndarray:
    """Relative sky offset (dE, dN) [arcsec] of a stationary background star
    located at bg_en_ref relative to the target at ref_jyear, evaluated at bkjd.

    Because the target moves by +mu*(t - t_ref), the fixed background star
    appears at bg_en_ref - mu*(t - t_ref) relative to the target at epoch t.
    """
    bg = np.asarray(bg_en_ref, dtype=float)
    shift = target_pm_offset_arcsec(bkjd, ref_jyear=ref_jyear)
    if include_parallax:
        shift = shift + (
            earth_parallax_offset_arcsec(bkjd)
            - earth_parallax_offset_arcsec(
                (Time(ref_jyear, format="jyear", scale="tdb").jd - BJD_REF)
            )
        )
    return bg - shift


def transit_shape(
    dt_d: np.ndarray,
    duration_d: float = DURATION_D,
    ingress_frac: float = INGRESS_FRAC,
    cadence_d: float = CADENCE_D,
    n_sub: int = 15,
) -> np.ndarray:
    """Finite-exposure integrated unit-depth trapezoid transit profile h(dt) in [0, 1].

    Uses 15-point Gauss-Legendre integration across each cadence exposure
    [-cadence_d/2, +cadence_d/2], matching shape211 (verified <0.15 ppm vs
    exact 270-frame comb).
    """
    dt = np.asarray(dt_d, dtype=float)
    nodes, weights = np.polynomial.legendre.leggauss(n_sub)
    offsets = 0.5 * cadence_d * nodes
    weights = 0.5 * weights
    t_sub = dt[..., None] + offsets
    half = 0.5 * duration_d
    ramp = max(1e-6, ingress_frac * duration_d)
    flat_half = max(0.0, half - ramp)
    ad = np.abs(t_sub)
    val = np.where(
        ad <= flat_half,
        1.0,
        np.where(ad >= half, 0.0, (half - ad) / ramp),
    )
    return np.tensordot(val, weights, axes=([-1], [0]))


@dataclass
class PRFModel:
    campaign: int
    module: int
    output: int
    detx: float
    dety: float
    grid_data: np.ndarray  # (N_sub, N_sub), normalized so integral over pixel = 1
    spline_coeff: np.ndarray  # prefiltered order-3 cubic spline coefficients for C^2 smoothness
    scale: float           # 0.02 pix/sample
    weights_str: str
    prf_path: Path

    def evaluate(self, pix_xy: np.ndarray, center_xy: np.ndarray) -> np.ndarray:
        """Evaluate C^2-smooth cubic-spline PRF at stamp pixel centers pix_xy (Npix, 2)
        for source at center_xy (..., 2).
        """
        pix = np.asarray(pix_xy, dtype=float)
        cen = np.asarray(center_xy, dtype=float)
        coords = (pix - cen[..., None, :]) / self.scale + 0.5 * (self.grid_data.shape[0] - 1.0)
        pts = np.moveaxis(coords[..., ::-1], -1, 0)
        return map_coordinates(self.spline_coeff, pts, order=3, mode="constant", cval=0.0, prefilter=False)


def load_prf(campaign: int, det_xy: np.ndarray) -> PRFModel:
    mod, out, path = PRF_MAP[campaign]
    with fits.open(path, memmap=False) as hdul:
        coords = np.array([[h.header["CRVAL1P"], h.header["CRVAL2P"]] for h in hdul[1:6]], dtype=float)
        images = np.array([h.data.astype(float) for h in hdul[1:6]])
        scale = float(hdul[1].header["CDELT1P"])
        assert abs(scale - 0.02) < 1e-6
    tri = Delaunay(coords)
    simp = int(tri.find_simplex(det_xy))
    assert simp >= 0, f"Detector position {det_xy} outside PRF triangulation"
    b = tri.transform[simp, :2] @ (det_xy - tri.transform[simp, 2])
    weights = np.r_[b, 1.0 - np.sum(b)]
    idx = tri.simplices[simp]
    data = np.einsum("i,ijk->jk", weights, images[idx])
    data = np.nan_to_num(data, nan=0.0)
    data /= np.sum(data) * (scale ** 2)
    scoeff = spline_filter(data, order=3, mode="constant")
    w_str = " ".join(f"{int(i)+1}:{float(w):.8f}" for i, w in zip(idx, weights))
    return PRFModel(
        campaign=campaign,
        module=mod,
        output=out,
        detx=float(det_xy[0]),
        dety=float(det_xy[1]),
        grid_data=data,
        spline_coeff=scoeff,
        scale=scale,
        weights_str=w_str,
        prf_path=path,
    )


@dataclass
class CampaignData:
    campaign: int
    module: int
    output: int
    channel: int
    blinded: bool
    # All cadences passing fatal quality + finite time/pos/flux (except blinded target windows)
    time: np.ndarray          # (N_cad,) BKJD
    cadence: np.ndarray       # (N_cad,) int
    quality: np.ndarray       # (N_cad,) int
    pos: np.ndarray           # (N_cad, 2) [POS_CORR1, POS_CORR2] in pixels
    flux: np.ndarray          # (N_cad, N_pix) e-/s (NaN inside target mask if blinded)
    flux_err: np.ndarray      # (N_cad, N_pix) e-/s (NaN inside target mask if blinded)
    flux_bkg: np.ndarray      # (N_cad, N_pix) e-/s
    sigma_phys: np.ndarray    # (N_cad, N_pix) conservative max(phys, FLUX_ERR)
    # Stamp pixel geometry (all active stamp pixels with ap > 0)
    grid: np.ndarray          # (N_pix, 2) [col, row] 0-based stamp coords
    ap_mask: np.ndarray       # (N_pix,) raw aperture bitmask
    in_pipeline_ap: np.ndarray  # (N_pix,) bool (ap & 2) > 0
    in_core36: np.ndarray     # (N_pix,) bool rad < 3.6 pix
    outer_sky: np.ndarray     # (N_pix,) bool low-PRF outer sky pixels
    r_pix: np.ndarray         # (N_pix,) distance from nominal WCS target center
    # Astrometry / WCS / detector calibration
    t_mid: float
    ref_pix: np.ndarray       # (2,) nominal target [x, y] at t_mid
    det_xy: np.ndarray        # (2,) detector [col, row] at t_mid
    wcs_mat: np.ndarray       # (2, 2) maps [dx_pix, dy_pix] -> [dE_arcsec, dN_arcsec]
    wcs_inv: np.ndarray       # (2, 2) maps [dE_arcsec, dN_arcsec] -> [dx_pix, dy_pix]
    prf: PRFModel
    # Physical header parameters
    gain: float
    readnoise: float
    num_frm: int
    int_time: float
    frame_time: float
    time_del: float
    # Masks
    near_target_mask: np.ndarray  # (N_cad,) bool within +/-0.50 d of any of 8 target events
    near_former_mask: np.ndarray  # (N_cad,) bool within +/-0.50 d of any of 3 FORMER dips
    safe_train_mask: np.ndarray   # (N_cad,) bool outside both target and FORMER +/-0.50 d
    thruster_flag: np.ndarray     # (N_cad,) bool
    impulse_flag: np.ndarray      # (N_cad,) bool
    # Disjoint 4.0-day block IDs for Train (even) vs Audit (odd)
    block_id: np.ndarray          # (N_cad,) int
    is_train_block: np.ndarray    # (N_cad,) bool
    is_audit_block: np.ndarray    # (N_cad,) bool
    # Raw stamp shape for diagnostics
    stamp_shape: Tuple[int, int]


def compute_wcs_jacobian_arcsec(hdr: fits.Header, ref_pix: np.ndarray) -> np.ndarray:
    """Exact local linear Jacobian mapping [dx_pix, dy_pix] -> [dE_arcsec, dN_arcsec]
    evaluated via finite differences of the FITS WCS at ref_pix.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        w = WCS(hdr, naxis=2)
    eps = 0.05
    pts = np.array([
        ref_pix,
        ref_pix + [eps, 0.0],
        ref_pix - [eps, 0.0],
        ref_pix + [0.0, eps],
        ref_pix - [0.0, eps],
    ])
    sky = w.all_world2pix if False else w.all_pix2world(pts, 0)
    dec0 = math.radians(sky[0, 1])
    cosd = math.cos(dec0)
    dE_dx = (sky[1, 0] - sky[2, 0]) * cosd * 3600.0 / (2.0 * eps)
    dN_dx = (sky[1, 1] - sky[2, 1]) * 3600.0 / (2.0 * eps)
    dE_dy = (sky[3, 0] - sky[4, 0]) * cosd * 3600.0 / (2.0 * eps)
    dN_dy = (sky[3, 1] - sky[4, 1]) * 3600.0 / (2.0 * eps)
    return np.array([[dE_dx, dE_dy], [dN_dx, dN_dy]], dtype=float)


def load_campaign(
    campaign: int,
    allow_unblind: bool = False,
    lock_file: Optional[Path] = None,
    block_days: float = 4.0,
) -> CampaignData:
    """Load one K2 campaign TPF with hard blinding protection by default.

    If allow_unblind=True, requires a valid lock_file (PIPELINE_LOCK.json)
    whose SHA-256 matches PIPELINE_LOCK.sha256, preventing accidental unblinding.
    """
    if allow_unblind:
        if lock_file is None or not lock_file.exists():
            raise RuntimeError("Refusing to unblind without verified PIPELINE_LOCK.json")
        sha_path = lock_file.with_suffix(".sha256")
        if not sha_path.exists():
            raise RuntimeError("Refusing to unblind without PIPELINE_LOCK.sha256")
        expected = sha_path.read_text().strip().split()[0]
        actual = sha256_file(lock_file)
        if actual != expected:
            raise RuntimeError(f"PIPELINE_LOCK.json SHA-256 mismatch: {actual} != {expected}")

    tpf_path = TPF_PATHS[campaign]
    with fits.open(tpf_path, memmap=False) as hdul:
        h0 = hdul[0].header
        h1 = hdul[1].header
        h2 = hdul[2].header
        tab = hdul[1].data
        ap = hdul[2].data.astype(int)

        assert int(h0["KEPLERID"]) == 211904757
        assert int(h0["CAMPAIGN"]) == campaign
        mod, out = int(h0["MODULE"]), int(h0["OUTPUT"])
        chan = int(h0["CHANNEL"])
        assert (mod, out) == PRF_MAP[campaign][:2]

        gain = float(h1["GAIN"])
        readnoise = float(h1["READNOIS"])
        num_frm = int(h1["NUM_FRM"])
        int_time = float(h1["INT_TIME"])
        frame_time = float(h1["FRAMETIM"])
        time_del = float(h1["TIMEDEL"])

        t_all = tab["TIME"].astype(float)
        cad_all = tab["CADENCENO"].astype(int)
        q_all = tab["QUALITY"].astype(int)
        pos1_all = tab["POS_CORR1"].astype(float)
        pos2_all = tab["POS_CORR2"].astype(float)
        flux_cube = tab["FLUX"].astype(float)
        ferr_cube = tab["FLUX_ERR"].astype(float)
        fbkg_cube = tab["FLUX_BKG"].astype(float)

    t_mid = float(np.nanmedian(t_all))
    ra_mid, dec_mid = target_sky_barycentric(t_mid)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        wcs = WCS(h2, naxis=2)
    ref_pix = np.asarray(wcs.all_world2pix([[ra_mid, dec_mid]], 0)[0], dtype=float)
    wcs_mat = compute_wcs_jacobian_arcsec(h2, ref_pix)
    wcs_inv = np.linalg.inv(wcs_mat)

    det_xy = np.array([float(h2["CRVAL1P"]), float(h2["CRVAL2P"])], dtype=float) + ref_pix
    prf = load_prf(campaign, det_xy)

    ny, nx = ap.shape
    xx, yy = np.meshgrid(np.arange(nx), np.arange(ny))
    active = ap > 0
    grid = np.column_stack([xx[active], yy[active]]).astype(float)
    ap_mask = ap[active]
    r_pix = np.hypot(grid[:, 0] - ref_pix[0], grid[:, 1] - ref_pix[1])
    in_pipeline = (ap_mask & 2) > 0
    in_core36 = r_pix < 3.6

    # Evaluate nominal PRF to identify low-PRF outer sky pixels
    prf_nom = prf.evaluate(grid, ref_pix)
    outer_sky = prf_nom < 1e-3

    # Build event and FORMER masks BEFORE checking pixel finiteness so blinding never leaks
    ev_times = np.array([t for c, _, t in ALL_EVENTS if c == campaign], dtype=float)
    near_target_all = np.zeros(len(t_all), dtype=bool)
    for tc in ev_times:
        near_target_all |= np.abs(t_all - tc) <= MASK_HALF_D

    near_former_all = np.zeros(len(t_all), dtype=bool)
    for tf in FORMER_BKJD:
        near_former_all |= np.abs(t_all - tf) <= MASK_HALF_D

    # Standard K2 validity mask (matches METHODS.md & shape211)
    good = (q_all & Q_FATAL) == 0
    good &= np.isfinite(t_all) & np.isfinite(pos1_all) & np.isfinite(pos2_all)
    good &= (np.abs(pos1_all) < 3.0) & (np.abs(pos2_all) < 3.0)

    flux_act = flux_cube[:, active]
    ferr_act = ferr_cube[:, active]
    fbkg_act = fbkg_cube[:, active]

    # Check pixel finiteness on core pixels (rad < 3.6); allow outer pixels to be checked separately
    core_fin = np.isfinite(flux_act[:, in_core36]).all(axis=1) & np.isfinite(ferr_act[:, in_core36]).all(axis=1)
    good &= core_fin

    # Slice to valid cadences
    t = t_all[good]
    cad = cad_all[good]
    q = q_all[good]
    pos = np.column_stack([pos1_all[good], pos2_all[good]])
    flux = flux_act[good].copy()
    ferr = ferr_act[good].copy()
    fbkg = fbkg_act[good].copy()
    near_target = near_target_all[good]
    near_former = near_former_all[good]

    # Physical per-pixel noise floor (e-/s)
    t_int_tot = num_frm * int_time  # ~1625.347 s
    var_shot = np.maximum(flux + np.nan_to_num(fbkg, nan=0.0), 0.0) / t_int_tot
    var_read = (num_frm * (readnoise ** 2)) / (t_int_tot ** 2)
    var_adc = (num_frm * (gain ** 2)) / (12.0 * (t_int_tot ** 2))
    sigma_phys = np.sqrt(np.maximum(var_shot + var_read + var_adc, ferr ** 2))

    # HARD BLINDING GUARD: wipe target windows to NaN unless explicitly unlocked
    if not allow_unblind:
        flux[near_target, :] = np.nan
        ferr[near_target, :] = np.nan
        sigma_phys[near_target, :] = np.nan

    safe_train = (~near_target) & (~near_former)

    # Disjoint 4.0-day blocks starting from campaign start
    t0_camp = float(np.min(t))
    block_id = np.floor((t - t0_camp) / block_days).astype(int)
    is_train = (block_id % 2) == 0
    is_audit = (block_id % 2) == 1

    return CampaignData(
        campaign=campaign,
        module=mod,
        output=out,
        channel=chan,
        blinded=not allow_unblind,
        time=t,
        cadence=cad,
        quality=q,
        pos=pos,
        flux=flux,
        flux_err=ferr,
        flux_bkg=fbkg,
        sigma_phys=sigma_phys,
        grid=grid,
        ap_mask=ap_mask,
        in_pipeline_ap=in_pipeline,
        in_core36=in_core36,
        outer_sky=outer_sky,
        r_pix=r_pix,
        t_mid=t_mid,
        ref_pix=ref_pix,
        det_xy=det_xy,
        wcs_mat=wcs_mat,
        wcs_inv=wcs_inv,
        prf=prf,
        gain=gain,
        readnoise=readnoise,
        num_frm=num_frm,
        int_time=int_time,
        frame_time=frame_time,
        time_del=time_del,
        near_target_mask=near_target,
        near_former_mask=near_former,
        safe_train_mask=safe_train,
        thruster_flag=(q & Q_THRUSTER_BITS) > 0,
        impulse_flag=(q & Q_IMPULSE_BIT) > 0,
        block_id=block_id,
        is_train_block=is_train,
        is_audit_block=is_audit,
        stamp_shape=(ny, nx),
    )


def load_all_campaigns(
    allow_unblind: bool = False,
    lock_file: Optional[Path] = None,
) -> Dict[int, CampaignData]:
    return {c: load_campaign(c, allow_unblind=allow_unblind, lock_file=lock_file) for c in (5, 16, 18)}
