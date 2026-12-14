"""Portable, self-contained K2 C5+C16+C18 data loader and transit-window preparer
for EPIC 211904757 / TIC 175264879 / Gaia DR4 660995883467817472.

Strict provenance & isolation guarantees:
- Reads ONLY already-cached K2 C5, C16, and C18 files for EPIC 211904757 under ./k2/archive/.
- Imports NO companion project code.
- Verifies SHA-256 checksums of all raw input files before use (fail-closed).
- Retrieves NO new light curves, TPFs, RV, spectroscopy, or external imagery.
"""

from __future__ import annotations

import gzip
import hashlib
import io
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

# Joint C5+C16+C18 supersampled transit ephemeris (8 transits: cycles 0,1,2,36,37,38,42,43)
T0_JOINT_BKJD = 2308.5064651
PERIOD_JOINT_D = 26.67147589
DURATION_NOMINAL_D = 0.06062  # ~1.455 h (T14 at circular TIC density, b=0.882)
DEPTH_NOMINAL = 0.001002      # ~1002 ppm K2-LC-smeared peak depth (~1015 ppm instantaneous)

# Discovery C5+C18 posterior median ephemeris (for ephemeris sensitivity check)
T0_DISC_BKJD = 2308.504852402967
PERIOD_DISC_D = 26.67149609928775

EXPTIME_K2_LC_D = 0.02043359821692  # 29.424 min (K2 TIMEDEL)
QUALITY_MASK = 1130799
CYCLES_BY_CAMP: Dict[int, np.ndarray] = {
    5: np.array([0, 1, 2], dtype=int),
    16: np.array([36, 37, 38], dtype=int),
    18: np.array([42, 43], dtype=int),
}

# Verified SHA-256 digests of cached K2 archive files for EPIC 211904757
# (True = hash of decompressed payload, matching k2 archive sidecar JSONs).
INPUT_MANIFEST: Dict[str, Tuple[str, str, bool]] = {
    "ever_5": (
        "k2/archive/everest_light/211904757_5.npz",
        "9c0db84adc4ec0a1bf34e4bebea3c19a7f14f7cf50f7a4a19ad6a4962bd148f3",
        False,
    ),
    "ever_16": (
        "k2/archive/test/211904757_ever16.fits.gz",
        "e7c1cf3fe82307b98ea60664f3812ef3ded3b060c865d24ffd57daddbd779106",
        True,
    ),
    "ever_18": (
        "k2/archive/everest_light/211904757_18.npz",
        "1e88a1bc7c46f194ac93499caab7554c44e06b196f2cd028d04d7b9bf429d3c9",
        False,
    ),
    "k2sff_5": (
        "k2/archive/train/211904757_c5.txt.gz",
        "6c2f5fe30e609ee2cd8653b7d779b34c030ca9a3dc6554be966643ec2762bea7",
        True,
    ),
    "k2sff_16": (
        "k2/archive/test/211904757_c16.txt.gz",
        "c1b4833e7978d0d7a43a2035fcee5c82fb60fd6385b545029365e6c32c5a7248",
        True,
    ),
    "k2sff_18": (
        "k2/archive/train/211904757_c18.txt.gz",
        "77995e135494552d4b75b39dfa618171534db945c5efd984777262f2e58d0251",
        True,
    ),
    "pdc_5": (
        "k2/archive/checks/211904757/mast_5.fits",
        "0f627c40be1e2e74626e2d0c98a03d4f33d0e5294dbca04533026d4d1ec88f60",
        False,
    ),
    "pdc_16": (
        "k2/archive/test/211904757_pdc16.fits",
        "4483a69129d0baa767cc5d4168b60c164890adb6068500c432b574ef917ed615",
        False,
    ),
    "pdc_18": (
        "k2/archive/checks/211904757/mast_18.fits",
        "eece56e5e471844d140ab206fe25b3fcd94d92b5a4069689857cf7204ffdbd18",
        False,
    ),
    "pdc_npz_5": (
        "k2/archive/pdc/211904757_c5.npz",
        "e5dc9dc59d86231f079317c988f82950e9bc815d67a2bdeac4b2b4fc5cba632e",
        False,
    ),
    "pdc_npz_18": (
        "k2/archive/pdc/211904757_c18.npz",
        "41c49f3efae1db1dc1e3e472103a77a35db9de52997c311dc57aa261912f3bf8",
        False,
    ),
    "tpf_5": (
        "k2/archive/combined/211904757/tpf_5.fits.gz",
        "5229c0f1d6b054b60c4a1bbbb67a169a15b2d7c0733570807bc03b5a8c1ac210",
        False,
    ),
    "tpf_16": (
        "k2/archive/combined/211904757/tpf_16.fits.gz",
        "ac0752b6ce3775488883f1a275d6c039914d81e4479b5e26ac792f6139d3ce57",
        False,
    ),
    "tpf_18": (
        "k2/archive/combined/211904757/tpf_18.fits.gz",
        "1a826230a5c7f667f9a892584f320076b9353d40c2332bb234fc5a37b86a2f9b",
        False,
    ),
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_and_read(root: Path, key: str) -> Tuple[Path, bytes, str, str]:
    rel, expected_sha, decompress_for_hash = INPUT_MANIFEST[key]
    path = root / rel
    raw = path.read_bytes()
    payload = gzip.decompress(raw) if decompress_for_hash else raw
    digest = sha256_bytes(payload)
    if digest != expected_sha:
        raise RuntimeError(
            f"Fail-closed SHA-256 mismatch for {key} ({rel}): got {digest}, expected {expected_sha}"
        )
    return path, payload, digest, rel


def mad(x: np.ndarray) -> float:
    med = np.median(x)
    return float(1.4826 * np.median(np.abs(x - med)))


def fold_phase(t: np.ndarray, t0: float = T0_JOINT_BKJD, period: float = PERIOD_JOINT_D) -> np.ndarray:
    return ((t - t0 + 0.5 * period) % period) - 0.5 * period


def load_k2_series(root: Path, camp: int, kind: str = "FCOR") -> Tuple[np.ndarray, np.ndarray, str]:
    """Load K2 campaign light curve -> (time_bkjd, norm_flux, sha256)."""
    if camp not in (5, 16, 18):
        raise ValueError(f"Unsupported campaign {camp}")

    if kind == "FCOR":
        key = f"ever_{camp}"
        path, payload, digest, _ = verify_and_read(root, key)
        if camp in (5, 18):
            with np.load(io.BytesIO(payload)) as d:
                t = d["t"].astype(float)
                f = d["f"].astype(float)
                qual = d["q"].astype(int)
        else:
            with fits.open(io.BytesIO(payload), memmap=False) as hdul:
                h0, h1 = hdul[0].header, hdul[1].header
                if h0.get("KEPLERID") is not None:
                    assert int(h0["KEPLERID"]) == 211904757
                if h0.get("CAMPAIGN") is not None:
                    assert int(h0["CAMPAIGN"]) == 16
                assert h1["BJDREFI"] == 2454833 and h1["TIMESYS"] == "TDB"
                d = hdul[1].data
                t = d["TIME"].astype(float)
                f = d["FCOR"].astype(float)
                qual = d["QUALITY"].astype(int)
        ok = ((qual & QUALITY_MASK) == 0) & np.isfinite(t) & np.isfinite(f) & (f > 0)
        return t[ok], f[ok] / np.median(f[ok]), digest

    if kind == "K2SFF":
        key = f"k2sff_{camp}"
        _, payload, digest, _ = verify_and_read(root, key)
        lines = payload.decode().splitlines()[1:]
        arr = np.array(
            [[float(x) for x in ln.split(",")[:2]] for ln in lines if ln.strip()],
            dtype=float,
        )
        t, f = arr[:, 0], arr[:, 1]
        ok = np.isfinite(t) & np.isfinite(f) & (f > 0)
        return t[ok], f[ok] / np.median(f[ok]), digest

    if kind in ("PDC", "SAP"):
        key = f"pdc_{camp}"
        path, _, digest, _ = verify_and_read(root, key)
        with fits.open(path, memmap=False) as hdul:
            h0, h1 = hdul[0].header, hdul[1].header
            assert int(h0["KEPLERID"]) == 211904757 and int(h0["CAMPAIGN"]) == camp
            assert int(h1["BJDREFI"]) == 2454833 and h1["TIMESYS"] == "TDB"
            d = hdul[1].data
            t = d["TIME"].astype(float)
            col = "PDCSAP_FLUX" if kind == "PDC" else "SAP_FLUX"
            f = d[col].astype(float)
            qual = d["SAP_QUALITY"].astype(int)
            ok = ((qual & QUALITY_MASK) == 0) & np.isfinite(t) & np.isfinite(f) & (f > 0)
        return t[ok], f[ok] / np.median(f[ok]), digest

    raise ValueError(f"Unknown light-curve kind: {kind}")


def load_aperture_geometry(root: Path, camp: int) -> dict:
    """Read local hash-verified K2 TPF (or fallback to _llc.fits APERTURE HDU)
    for mean image, WCS, optimal aperture (bit 2), and full stamp (bit 1).
    """
    tpf_key = f"tpf_{camp}"
    tpf_rel = INPUT_MANIFEST[tpf_key][0]
    if (root / tpf_rel).exists():
        path, _, digest, rel = verify_and_read(root, tpf_key)
        with fits.open(path, memmap=False) as hdul:
            h0, h1, h2 = hdul[0].header, hdul[1].header, hdul[2].header
            assert int(h0["KEPLERID"]) == 211904757 and int(h0["CAMPAIGN"]) == camp
            flux_cube = hdul[1].data["FLUX"]
            with np.errstate(invalid="ignore"):
                mean_img = np.nanmean(flux_cube, axis=0)
            ap_mask = hdul[2].data.astype(int)
            col0 = int(h1["1CRV4P"])
            row0 = int(h1["2CRV4P"])
            rows, cols = np.nonzero(np.bitwise_and(ap_mask, 2))
            opt_ap = np.column_stack([cols + col0, rows + row0])
            frows, fcols = np.nonzero(np.bitwise_and(ap_mask, 1))
            full_ap = np.column_stack([fcols + col0, frows + row0])
            wcs = WCS(h2)
        return {
            "campaign": camp,
            "rel_path": rel,
            "sha256": digest,
            "stamp_image": mean_img,
            "ap_mask": ap_mask,
            "col0": col0,
            "row0": row0,
            "opt_aperture": opt_ap,
            "full_stamp_aperture": full_ap,
            "wcs": wcs,
            "crowdsap": float(h1.get("CROWDSAP", np.nan)),
            "flfrcsap": float(h1.get("FLFRCSAP", np.nan)),
            "timedel": float(h1.get("TIMEDEL", EXPTIME_K2_LC_D)),
            "kepmag": float(h0.get("KEPMAG", np.nan)),
        }

    path, _, digest, rel = verify_and_read(root, f"pdc_{camp}")
    with fits.open(path, memmap=False) as hdul:
        h0, h1, h2 = hdul[0].header, hdul[1].header, hdul[2].header
        assert int(h0["KEPLERID"]) == 211904757 and int(h0["CAMPAIGN"]) == camp
        ap_mask = hdul[2].data.astype(int)
        col0 = int(h2["CRVAL1P"])
        row0 = int(h2["CRVAL2P"])
        rows, cols = np.nonzero(np.bitwise_and(ap_mask, 2))
        opt_ap = np.column_stack([cols + col0, rows + row0])
        frows, fcols = np.nonzero(np.bitwise_and(ap_mask, 1))
        full_ap = np.column_stack([fcols + col0, frows + row0])
        wcs = WCS(h2)
        stamp_img = ap_mask.astype(float)
    return {
        "campaign": camp,
        "rel_path": rel,
        "sha256": digest,
        "stamp_image": stamp_img,
        "ap_mask": ap_mask,
        "col0": col0,
        "row0": row0,
        "opt_aperture": opt_ap,
        "full_stamp_aperture": full_ap,
        "wcs": wcs,
        "crowdsap": float(h1.get("CROWDSAP", np.nan)),
        "flfrcsap": float(h1.get("FLFRCSAP", np.nan)),
        "timedel": float(h1.get("TIMEDEL", EXPTIME_K2_LC_D)),
        "kepmag": float(h0.get("KEPMAG", np.nan)),
    }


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
    poly_deg: int
    half_window_d: float
    oot_inner_d: float
    clip_pos_sigma: Optional[float]
    n_clipped_pos: int
    t0_bkjd: float
    period_d: float
    source_hashes: Dict[str, str]


def prepare_folded_transit_lc(
    root: Path,
    kind: str = "FCOR",
    campaigns: Tuple[int, ...] = (5, 16, 18),
    poly_deg: int = 1,
    half_window_d: float = 0.20,
    oot_inner_d: float = 0.055,
    clip_pos_sigma: Optional[float] = 3.5,
    t0: float = T0_JOINT_BKJD,
    period: float = PERIOD_JOINT_D,
    label: str = "",
) -> PreparedLightCurve:
    """Build a cleanly detrended, phase-folded normalized transit light curve.

    Baseline polynomials are fit strictly to out-of-transit wings (|dt| > oot_inner_d)
    using iterative sigma clipping on OOT points so flares/outliers never bias the
    continuum. Optional positive-only clipping removes upward flares (e.g. +4521 ppm
    in C5 cycle 1) without ever clipping negative transit points.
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

        for cyc in CYCLES_BY_CAMP[camp]:
            mid = t0 + int(cyc) * period
            take = np.abs(t - mid) <= half_window_d
            if int(np.sum(take)) < 8:
                continue
            tw = t[take]
            zw = y_ppm[take].copy()
            dt_ev = tw - mid
            oot = np.abs(dt_ev) > oot_inner_d
            if int(np.sum(oot & (dt_ev < 0))) < 2 or int(np.sum(oot & (dt_ev > 0))) < 2:
                continue

            # Robust iterative polynomial baseline fit strictly on OOT wings
            if poly_deg >= 0:
                X = np.vander(dt_ev / half_window_d, poly_deg + 1, increasing=True)
                keep_fit = oot.copy()
                sd_loc = diff_sig
                for _ in range(4):
                    coef = np.linalg.lstsq(X[keep_fit], zw[keep_fit], rcond=None)[0]
                    resid = zw - X @ coef
                    sd_loc = max(diff_sig, mad(resid[keep_fit]))
                    new_keep = oot & (np.abs(resid) < 3.5 * sd_loc)
                    if int(np.sum(new_keep)) >= poly_deg + 3:
                        keep_fit = new_keep
                zw = zw - X @ coef
            else:
                sd_loc = diff_sig

            # Optional positive-only flare clipping (never clips negative transit points)
            if clip_pos_sigma is not None:
                keep_pos = zw < clip_pos_sigma * sd_loc
                n_clipped_pos += int(np.sum(~keep_pos))
                dt_ev = dt_ev[keep_pos]
                zw = zw[keep_pos]
                oot = np.abs(dt_ev) > oot_inner_d

            # Measure correlated 3-cadence (~1.47 h, transit-scale) bin means on OOT wings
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
    in_tr = np.abs(dt_cat) <= 0.5 * DURATION_NOMINAL_D
    oot_res = flux_cat[oot_all] - 1.0

    camp_counts = [int(np.sum(camp_cat == c)) for c in campaigns]
    sigma_white = float(
        np.sqrt(
            sum(n * (s * 1e-6) ** 2 for n, s in zip(camp_counts, white_sigs))
            / max(1, sum(camp_counts))
        )
    )
    sigma_oot_rms = float(np.std(oot_res, ddof=1))
    sigma_oot_mad = float(mad(oot_res))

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
        label=label or f"{kind}_C{'+'.join(map(str, campaigns))}_deg{poly_deg}",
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
        poly_deg=poly_deg,
        half_window_d=half_window_d,
        oot_inner_d=oot_inner_d,
        clip_pos_sigma=clip_pos_sigma,
        n_clipped_pos=n_clipped_pos,
        t0_bkjd=t0,
        period_d=period,
        source_hashes=hashes,
    )


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    configs = [
        ("FCOR_C5+16+18_d1_clip", dict(kind="FCOR", campaigns=(5, 16, 18), poly_deg=1, clip_pos_sigma=3.5)),
        ("FCOR_C5+16+18_d1_noclip", dict(kind="FCOR", campaigns=(5, 16, 18), poly_deg=1, clip_pos_sigma=None)),
        ("FCOR_C5+16+18_d2_clip", dict(kind="FCOR", campaigns=(5, 16, 18), poly_deg=2, clip_pos_sigma=3.5)),
        ("FCOR_C5+18_disc", dict(kind="FCOR", campaigns=(5, 18), poly_deg=1, clip_pos_sigma=3.5)),
        ("FCOR_C16_only", dict(kind="FCOR", campaigns=(16,), poly_deg=1, clip_pos_sigma=3.5)),
        ("K2SFF_C5+16+18_d1_clip", dict(kind="K2SFF", campaigns=(5, 16, 18), poly_deg=1, clip_pos_sigma=3.5)),
        ("PDC_C5+16+18_d1_clip", dict(kind="PDC", campaigns=(5, 16, 18), poly_deg=1, clip_pos_sigma=3.5)),
        ("SAP_C5+16+18_d1_clip", dict(kind="SAP", campaigns=(5, 16, 18), poly_deg=1, clip_pos_sigma=3.5)),
    ]
    for name, kw in configs:
        lc = prepare_folded_transit_lc(root, label=name, **kw)
        print(
            f"{name:24s}: ev={lc.n_events} N={lc.n_points:3d} n_in={lc.n_in_transit:2d} "
            f"clip={lc.n_clipped_pos:2d} "
            f"sig_w={lc.sigma_white*1e6:5.1f} oot_rms={lc.sigma_oot_rms*1e6:5.1f} "
            f"oot_mad={lc.sigma_oot_mad*1e6:5.1f} beta={lc.beta_red:.2f} "
            f"sig_red={lc.sigma_red_inflated*1e6:5.1f} ppm | "
            f"box_d={lc.observed_depth_box*1e6:5.1f}±{lc.observed_depth_err_white*1e6:4.1f} ppm"
        )
