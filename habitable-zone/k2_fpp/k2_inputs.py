"""Portable, self-contained K2 C6+C17 data loader and transit-window preparer
for EPIC 212609826 / TIC 178927572.

Strict provenance & isolation guarantees:
- Reads ONLY already-acquired K2 C6 and C17 files for EPIC 212609826 under ./k2/archive/
  and static catalog tables under ./provenance/fields/epic212609826/.
- Imports NO companion project code.
- Verifies SHA-256 checksums of all raw input files before use.
- Retrieves NO new light curves or external imagery.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter
from scipy.optimize import minimize_scalar

# Provisional K2-only exploratory ephemeris (median posterior from K2 C6+C17 PDC)
T0_BKJD = 2387.4404881000683
PERIOD_D = 17.95116078257756
DURATION_D = 0.04691123163568897  # ~1.126 h
DEPTH_NOMINAL = 0.00578
EXPTIME_K2_LC_D = 0.02043359821692  # ~29.424 min (K2 TIMEDEL)
QUALITY_MASK = 1130799
CYCLES_BY_CAMP = {6: np.arange(0, 5), 17: np.arange(54, 58)}

# Expected SHA-256 digests from ./k2/findings/secondary/212609826/combined/sources.csv
# (for .txt.gz K2SFF files, sources.csv records the decompressed text SHA-256).
INPUT_MANIFEST = {
    "tpf_6": (
        "k2/archive/checks/212609826/tpf_6.fits.gz",
        "a462fdebfb6d30921e8fe48696238e37ce976cb55c2f9abfe747fd6688940b4b",
        False,
    ),
    "pdc_6": (
        "k2/archive/checks/212609826/mast_6.fits",
        "6579c43b2bd373d46db77a2dc9355e20d5952de5112873f6f114ac593894398d",
        False,
    ),
    "k2sff_6": (
        "k2/archive/train/212609826_c6.txt.gz",
        "c95d05fea049bcda266462552b3d8327e94d6e14926073cbd6270975c925443e",
        True,
    ),
    "alt_6": (
        "k2/archive/checks/212609826/ever_6.fits",
        "474bcb10817595ceccb4304b3a3f12a9d686d9b1db2d657e3f37da33491885c2",
        False,
    ),
    "tpf_17": (
        "k2/archive/combined/212609826/tpf_17.fits.gz",
        "0a58b9843969e743074431a58a6e1ab4c947c0246ad3e5137d01c8ea84f2b3c1",
        False,
    ),
    "pdc_17": (
        "k2/archive/test/212609826_pdc17.fits",
        "17e4b0c7542190ad5fa877862e1d9828826d3c3875a8634887e79427a9c509e8",
        False,
    ),
    "k2sff_17": (
        "k2/archive/test/212609826_c17.txt.gz",
        "e80230a2ba87a44e924a3e9abaa37fb84af5762e9d9fa746eb0ecef5e7cd0814",
        True,
    ),
    "alt_17": (
        "k2/archive/records/212609826/212609826P-ic20150523a.csv",
        "fb4507d8b455105e7a1ca5cda605632653752a465a1bce38b01a6d9b26a9f224",
        False,
    ),
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_and_read(root: Path, key: str) -> Tuple[Path, bytes, str]:
    rel, expected_sha, decompress_for_hash = INPUT_MANIFEST[key]
    path = root / rel
    raw = path.read_bytes()
    payload = gzip.decompress(raw) if decompress_for_hash else raw
    digest = sha256_bytes(payload)
    if digest != expected_sha:
        raise RuntimeError(
            f"SHA-256 mismatch for {key} ({path}): got {digest}, expected {expected_sha}"
        )
    return path, payload, digest


def mad(x: np.ndarray) -> float:
    med = np.median(x)
    return float(1.4826 * np.median(np.abs(x - med)))


def fold_phase(t: np.ndarray, t0: float = T0_BKJD, period: float = PERIOD_D) -> np.ndarray:
    return ((t - t0 + 0.5 * period) % period) - 0.5 * period


def load_k2_series(root: Path, camp: int, kind: str = "PDC") -> Tuple[np.ndarray, np.ndarray, str]:
    """Load K2 campaign light curve -> (time_bkjd, norm_flux, sha256)."""
    if camp not in (6, 17):
        raise ValueError(f"Unsupported campaign {camp}")
    if kind in ("PDC", "SAP"):
        key = f"pdc_{camp}"
        path, _, digest = verify_and_read(root, key)
        with fits.open(path, memmap=False) as hdul:
            h0 = hdul[0].header
            h1 = hdul[1].header
            assert h0["KEPLERID"] == 212609826 and h0["CAMPAIGN"] == camp
            assert h1["BJDREFI"] == 2454833 and h1["TIMESYS"] == "TDB"
            d = hdul[1].data
            t = d["TIME"].astype(float)
            col = "PDCSAP_FLUX" if kind == "PDC" else "SAP_FLUX"
            f = d[col].astype(float)
            qual = d["SAP_QUALITY"].astype(int)
            ok = ((qual & QUALITY_MASK) == 0) & np.isfinite(t) & np.isfinite(f) & (f > 0)
        return t[ok], f[ok] / np.median(f[ok]), digest

    if kind == "K2SFF":
        key = f"k2sff_{camp}"
        _, payload, digest = verify_and_read(root, key)
        lines = payload.decode().splitlines()[1:]
        arr = np.array(
            [[float(x) for x in ln.split(",")[:2]] for ln in lines if ln.strip()],
            dtype=float,
        )
        t, f = arr[:, 0], arr[:, 1]
        ok = np.isfinite(t) & np.isfinite(f) & (f > 0)
        return t[ok], f[ok] / np.median(f[ok]), digest

    if kind == "ALT":
        key = f"alt_{camp}"
        path, payload, digest = verify_and_read(root, key)
        if camp == 6:
            with fits.open(path, memmap=False) as hdul:
                h1 = hdul[1].header
                assert h1["BJDREFI"] == 2454833 and h1["TIMESYS"] == "TDB"
                d = hdul[1].data
                t = d["TIME"].astype(float)
                f = d["FCOR"].astype(float)
                qual = d["QUALITY"].astype(int)
                ok = ((qual & QUALITY_MASK) == 0) & np.isfinite(t) & np.isfinite(f) & (f > 0)
            return t[ok], f[ok] / np.median(f[ok]), digest
        else:
            rows = list(
                csv.DictReader(
                    ln for ln in payload.decode().splitlines() if not ln.startswith("#")
                )
            )
            t = np.array([float(r["t"]) - 2454833.0 for r in rows], dtype=float)
            f = np.array([float(r["fdt_t_roll_2D"] or "nan") for r in rows], dtype=float)
            fmask = np.array([r["fmask"].lower() == "false" for r in rows], dtype=bool)
            ok = fmask & np.isfinite(t) & np.isfinite(f) & (f > 0)
            return t[ok], f[ok] / np.median(f[ok]), digest

    raise ValueError(f"Unknown light-curve kind: {kind}")


def load_tpf_geometry(root: Path, camp: int) -> dict:
    """Read local hash-verified K2 TPF for WCS, mean image, and optimal aperture."""
    path, _, digest = verify_and_read(root, f"tpf_{camp}")
    with fits.open(path, memmap=False) as hdul:
        h0 = hdul[0].header
        h1 = hdul[1].header
        h2 = hdul[2].header
        assert h0["KEPLERID"] == 212609826 and h0["CAMPAIGN"] == camp
        mean_img = np.nanmean(hdul[1].data["FLUX"], axis=0)
        ap_mask = hdul[2].data.astype(int)
        col0 = int(h1["1CRV4P"])
        row0 = int(h1["2CRV4P"])
        rows, cols = np.nonzero(np.bitwise_and(ap_mask, 2))
        opt_ap = np.column_stack([cols + col0, rows + row0])
        wcs = WCS(h2)
    return {
        "campaign": camp,
        "path": str(path.relative_to(root)),
        "sha256": digest,
        "mean_image": mean_img,
        "ap_mask": ap_mask,
        "col0": col0,
        "row0": row0,
        "opt_aperture": opt_ap,
        "wcs": wcs,
        "crowdsap": float(h1.get("CROWDSAP", np.nan)),
        "flfrcsap": float(h1.get("FLFRCSAP", np.nan)),
        "timedel": float(h1.get("TIMEDEL", EXPTIME_K2_LC_D)),
    }


def _rot_design(t: np.ndarray, center: float, prot: float, nharm: int) -> np.ndarray:
    ang = (2.0 * np.pi / prot) * (t - center)[:, None] * np.arange(1, nharm + 1)
    return np.column_stack([np.ones(len(t)), t - center, np.sin(ang), np.cos(ang)])


def estimate_rotation_period(
    t: np.ndarray, y_ppm: np.ndarray, t0: float = T0_BKJD, period: float = PERIOD_D
) -> float:
    """Measure the narrow ~0.443 d rotation period using out-of-transit points only."""
    omit = np.abs(fold_phase(t, t0, period)) < 0.12
    hp = y_ppm - median_filter(y_ppm, size=65, mode="nearest")
    s = mad(hp)
    keep = (~omit) & (np.abs(hp) < 4.5 * s)
    x = t[keep]
    z = np.clip(hp[keep], -3.0 * s, 3.0 * s)
    medx = float(np.median(x))

    def obj(pr: float) -> float:
        A = _rot_design(x, medx, pr, 3)
        coef = np.linalg.lstsq(A, z, rcond=None)[0]
        return float(np.mean((z - A @ coef) ** 2))

    res = minimize_scalar(obj, bounds=(0.4427, 0.4442), method="bounded", options={"xatol": 2e-9})
    return float(res.x)


def fit_local_rotation(
    t: np.ndarray,
    y_ppm: np.ndarray,
    t_eval: np.ndarray,
    center: float,
    prot: float,
    nharm: int = 5,
    radius_d: float = 3.0,
    omit_mask: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, float]:
    """Iteratively reweighted local harmonic rotation model fit strictly outside transit."""
    use = np.abs(t - center) < radius_d
    if omit_mask is not None:
        use = use & (~omit_mask)
    tx, zy = t[use], y_ppm[use]
    if len(zy) < 15 + 2 * nharm:
        raise ValueError(f"Insufficient points ({len(zy)}) for local rotation model")
    A = _rot_design(tx, center, prot, nharm)
    B = _rot_design(t_eval, center, prot, nharm)
    wt = (1.0 - ((tx - center) / radius_d) ** 2) ** 2
    omega = wt.copy()
    sd = mad(zy)
    for _ in range(4):
        WA = omega[:, None] * A
        coef = np.linalg.solve(A.T @ WA, WA.T @ zy)
        diff = zy - A @ coef
        sd = max(mad(diff), 70.0)
        omega = wt / (1.0 + (diff / (3.5 * sd)) ** 4)
    return B @ coef, float(sd)


@dataclass
class PreparedLightCurve:
    label: str
    kind: str
    campaigns: Tuple[int, ...]
    time_from_mid_d: np.ndarray
    flux: np.ndarray
    campaign_ids: np.ndarray
    cycle_ids: np.ndarray
    n_events: int
    n_points: int
    n_in_transit: int
    sigma_white: float
    sigma_oot_rms: float
    sigma_oot_mad: float
    beta_red: float
    sigma_red_inflated: float
    observed_depth_box: float
    observed_depth_err_white: float
    observed_depth_err_red: float
    nharm: int
    poly_deg: int
    half_window_d: float
    clip_pos_sigma: Optional[float]
    n_clipped_pos: int
    source_hashes: Dict[str, str]


def prepare_folded_transit_lc(
    root: Path,
    kind: str = "PDC",
    campaigns: Tuple[int, ...] = (6, 17),
    nharm: int = 5,
    rot_radius_d: float = 3.0,
    poly_deg: int = 2,
    half_window_d: float = 0.16,
    oot_inner_d: float = 0.043,
    clip_pos_sigma: Optional[float] = 3.5,
    t0: float = T0_BKJD,
    period: float = PERIOD_D,
    label: str = "",
) -> PreparedLightCurve:
    """Build a cleanly detrended, phase-folded normalized transit light curve.

    All rotational and polynomial detrending is fit strictly to out-of-transit
    wings (|dt| > oot_inner_d) so the transit profile is not distorted.
    """
    all_dt: List[np.ndarray] = []
    all_flux: List[np.ndarray] = []
    all_camp: List[np.ndarray] = []
    all_cyc: List[np.ndarray] = []
    white_sigs: List[float] = []
    per_event_oot_means: List[float] = []
    n_clipped_pos = 0
    n_events = 0
    hashes: Dict[str, str] = {}

    for camp in campaigns:
        t, f_norm, digest = load_k2_series(root, camp, kind)
        hashes[f"{kind}_C{camp}"] = digest
        y_ppm = (f_norm - 1.0) * 1e6
        dt_cad = np.diff(t)
        diff_sig = mad(np.diff(y_ppm)[dt_cad < 1.5 * EXPTIME_K2_LC_D]) / np.sqrt(2.0)
        white_sigs.append(diff_sig)

        prot = estimate_rotation_period(t, y_ppm, t0=t0, period=period) if nharm > 0 else np.nan
        omit_all = np.abs(fold_phase(t, t0, period)) < max(0.16, oot_inner_d)

        for cyc in CYCLES_BY_CAMP[camp]:
            mid = t0 + cyc * period
            take = np.abs(t - mid) <= half_window_d
            if np.sum(take) < 8:
                continue
            tw = t[take]
            zw = y_ppm[take].copy()
            if nharm > 0:
                rot_mod, rot_sd = fit_local_rotation(
                    t, y_ppm, tw, mid, prot, nharm=nharm, radius_d=rot_radius_d, omit_mask=omit_all
                )
                zw = zw - rot_mod
            else:
                rot_sd = diff_sig

            # Optional positive-only flare clipping (never clips negative transit points)
            if clip_pos_sigma is not None and nharm > 0:
                keep_pos = zw < clip_pos_sigma * rot_sd
                n_clipped_pos += int(np.sum(~keep_pos))
                tw = tw[keep_pos]
                zw = zw[keep_pos]

            dt_ev = tw - mid
            oot = np.abs(dt_ev) > oot_inner_d
            if np.sum(oot & (dt_ev < 0)) < 2 or np.sum(oot & (dt_ev > 0)) < 2:
                continue

            # Local polynomial baseline fit strictly on out-of-transit wings
            if poly_deg >= 0:
                X = np.vander(dt_ev / half_window_d, poly_deg + 1, increasing=True)
                keep_fit = oot.copy()
                for _ in range(3):
                    coef = np.linalg.lstsq(X[keep_fit], zw[keep_fit], rcond=None)[0]
                    resid = zw - X @ coef
                    sd_loc = max(diff_sig, mad(resid[keep_fit]))
                    new_keep = oot & (np.abs(resid) < 5.0 * sd_loc)
                    if np.sum(new_keep) >= poly_deg + 3:
                        keep_fit = new_keep
                zw = zw - X @ coef

            # Measure correlated bin average on OOT wings (2-3 cadence bins ~ transit duration)
            oot_vals = zw[oot]
            for side_mask in (oot & (dt_ev < 0), oot & (dt_ev > 0)):
                sv = zw[side_mask]
                if len(sv) >= 3:
                    for k0 in range(0, len(sv) - 2, 3):
                        per_event_oot_means.append(float(np.mean(sv[k0 : k0 + 3])))

            all_dt.append(dt_ev)
            all_flux.append(1.0 + zw * 1e-6)
            all_camp.append(np.full(len(dt_ev), camp, dtype=int))
            all_cyc.append(np.full(len(dt_ev), int(cyc), dtype=int))
            n_events += 1

    dt_cat = np.concatenate(all_dt)
    flux_cat = np.concatenate(all_flux)
    camp_cat = np.concatenate(all_camp)
    cyc_cat = np.concatenate(all_cyc)
    order = np.argsort(dt_cat)
    dt_cat = dt_cat[order]
    flux_cat = flux_cat[order]
    camp_cat = camp_cat[order]
    cyc_cat = cyc_cat[order]

    oot_all = np.abs(dt_cat) > oot_inner_d
    in_tr = np.abs(dt_cat) <= 0.5 * DURATION_D
    oot_res = flux_cat[oot_all] - 1.0

    # Weighted/pooled white noise in flux units
    # Weight each campaign's diff_sig by its point count
    camp_counts = [int(np.sum(camp_cat == c)) for c in campaigns]
    sigma_white = float(
        np.sqrt(
            sum(n * (s * 1e-6) ** 2 for n, s in zip(camp_counts, white_sigs))
            / max(1, sum(camp_counts))
        )
    )
    sigma_oot_rms = float(np.std(oot_res, ddof=1))
    sigma_oot_mad = float(mad(oot_res))

    # Red-noise factor beta on 3-cadence (~1.47 h, transit-scale) OOT bins
    if len(per_event_oot_means) >= 5:
        bin_rms = float(np.std(np.array(per_event_oot_means) * 1e-6, ddof=1))
        expected_white_bin = sigma_oot_rms / np.sqrt(3.0)
        beta_red = float(max(1.0, bin_rms / max(expected_white_bin, 1e-9)))
    else:
        beta_red = 1.0

    sigma_red_inflated = float(max(sigma_oot_rms, sigma_white) * beta_red)
    obs_depth = float(1.0 - np.mean(flux_cat[in_tr])) if np.any(in_tr) else np.nan
    n_in = int(np.sum(in_tr))
    obs_err_w = float(sigma_white / np.sqrt(max(1, n_in)))
    obs_err_r = float(sigma_red_inflated / np.sqrt(max(1, n_in)))

    return PreparedLightCurve(
        label=label or f"{kind}_C{'+'.join(map(str, campaigns))}_h{nharm}_deg{poly_deg}",
        kind=kind,
        campaigns=campaigns,
        time_from_mid_d=dt_cat,
        flux=flux_cat,
        campaign_ids=camp_cat,
        cycle_ids=cyc_cat,
        n_events=n_events,
        n_points=int(len(dt_cat)),
        n_in_transit=n_in,
        sigma_white=sigma_white,
        sigma_oot_rms=sigma_oot_rms,
        sigma_oot_mad=sigma_oot_mad,
        beta_red=beta_red,
        sigma_red_inflated=sigma_red_inflated,
        observed_depth_box=obs_depth,
        observed_depth_err_white=obs_err_w,
        observed_depth_err_red=obs_err_r,
        nharm=nharm,
        poly_deg=poly_deg,
        half_window_d=half_window_d,
        clip_pos_sigma=clip_pos_sigma,
        n_clipped_pos=n_clipped_pos,
        source_hashes=hashes,
    )


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    configs = [
        ("PDC_C6+17_h5_clip", dict(kind="PDC", campaigns=(6, 17), nharm=5, poly_deg=2, clip_pos_sigma=3.5)),
        ("PDC_C6+17_h5_noclip", dict(kind="PDC", campaigns=(6, 17), nharm=5, poly_deg=2, clip_pos_sigma=None)),
        ("PDC_C6+17_h0_poly2", dict(kind="PDC", campaigns=(6, 17), nharm=0, poly_deg=2, clip_pos_sigma=None)),
        ("PDC_C6_h5_clip", dict(kind="PDC", campaigns=(6,), nharm=5, poly_deg=2, clip_pos_sigma=3.5)),
        ("PDC_C17_h5_clip", dict(kind="PDC", campaigns=(17,), nharm=5, poly_deg=2, clip_pos_sigma=3.5)),
        ("K2SFF_C6+17_h5_clip", dict(kind="K2SFF", campaigns=(6, 17), nharm=5, poly_deg=2, clip_pos_sigma=3.5)),
        ("ALT_C6+17_h5_clip", dict(kind="ALT", campaigns=(6, 17), nharm=5, poly_deg=2, clip_pos_sigma=3.5)),
        ("SAP_C6+17_h5_clip", dict(kind="SAP", campaigns=(6, 17), nharm=5, poly_deg=2, clip_pos_sigma=3.5)),
    ]
    for name, kw in configs:
        lc = prepare_folded_transit_lc(root, label=name, **kw)
        print(
            f"{name:22s}: ev={lc.n_events} N={lc.n_points:3d} n_in={lc.n_in_transit:2d} "
            f"clip={lc.n_clipped_pos} "
            f"sig_w={lc.sigma_white*1e6:5.0f} oot_rms={lc.sigma_oot_rms*1e6:5.0f} "
            f"oot_mad={lc.sigma_oot_mad*1e6:5.0f} beta={lc.beta_red:.2f} "
            f"sig_red={lc.sigma_red_inflated*1e6:5.0f} ppm | "
            f"box_d={lc.observed_depth_box*1e6:5.0f}±{lc.observed_depth_err_white*1e6:4.0f} ppm"
        )
