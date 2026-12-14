"""Deterministic circular aperture photometry on verified Sinistro stamps.

Supports both 1x1 (0.389"/pix) and 2x2 (0.778"/pix) Sinistro CCDSUM binning by
scaling all pixel radii by 1/bin_factor so physical angular apertures (primary
18, 20, 22 unbinned-equivalent pix = 7.00", 7.78", 8.56") and sky annulus
(25-35 unbinned-equivalent pix = 9.72"-13.62") match identically across binning modes.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from common import DATA, PROTO, RECEIPTS, peak_rss_mb
from fetch_stamps import STAGE1_SEAL, check_allocation, verify_saved_stamps

HALF = 36
Y_GRID, X_GRID = np.mgrid[-HALF : HALF + 1, -HALF : HALF + 1].astype(float)
R_GRID = np.hypot(X_GRID, Y_GRID)
APERTURE_RADII = (8, 10, 12, 14, 16, 18, 20, 22, 24)
SKY_INNER = 25.0
SKY_OUTER = 35.0


def parse_bin_factor(ccdsum) -> float:
    if ccdsum is None:
        return 1.0
    parts = str(ccdsum).strip().split()
    bx = float(parts[0])
    by = float(parts[1]) if len(parts) > 1 else bx
    assert abs(bx - by) < 1e-6 and bx in (1.0, 2.0), f"Unsupported CCDSUM={ccdsum}"
    return bx


def build_neighbor_masks(
    stamps_df: pd.DataFrame,
    field_df: pd.DataFrame,
    cen_ra: float,
    cen_dec: float,
    bin_fac: float = 1.0,
):
    """Map Gaia DR3 field neighbors (G < 20.5) into each stamp's local pixel coordinates."""
    G = stamps_df[["a23", "d23"]].to_numpy(float)
    cen = np.array([cen_ra, cen_dec], dtype=float)
    scale = np.array([3600.0 * np.cos(np.radians(cen_dec)), 3600.0], dtype=float)
    W = np.c_[np.ones(len(G)), (G - cen) * scale]
    J = np.linalg.lstsq(W, stamps_df[["x", "y"]].to_numpy(float), rcond=None)[0][1:]
    # Sinistro plate scale ~0.389*bin_fac "/pix -> |det(J)| ~ 6.6 / bin_fac^2
    assert abs(np.linalg.det(J)) > (5.5 / (bin_fac ** 2)), f"Unexpected Jacobian det={np.linalg.det(J)} (bin={bin_fac})"

    coords = field_df[["a23", "d23"]].to_numpy(float) * scale
    sids = field_df["source_id"].to_numpy(np.int64)
    mags = field_df["phot_g_mean_mag"].to_numpy(float)
    tree = cKDTree(coords)
    masks = []
    for i, u in enumerate(stamps_df.itertuples()):
        p = G[i] * scale
        idxs = tree.query_ball_point(p, 25.0)
        frac_xy = (np.array([u.x, u.y]) + 0.5) % 1.0 - 0.5
        dots = []
        for idx in idxs:
            if int(sids[idx]) == int(u.source_id):
                continue
            d = (coords[idx] - p) @ J + frac_xy
            r_mask = float(np.clip(20.0 - 1.6 * (mags[idx] - 15.0), 10.0, 31.0)) / bin_fac
            dots.append((float(d[0]), float(d[1]), r_mask))
        masks.append(dots)
    return masks


def estimate_sky(data: np.ndarray, valid: np.ndarray, bin_fac: float = 1.0):
    """Iterative sigma-clipped planar sky fit in physical 25-35 unbinned-pix annulus."""
    good = valid.copy()
    norm = 30.0 / bin_fac
    design = np.stack([np.ones_like(X_GRID), X_GRID / norm, Y_GRID / norm], axis=-1)
    min_pix = int(round(250 / (bin_fac ** 2)))
    b = np.zeros(3, dtype=float)
    for k in range(4):
        if int(good.sum()) < min_pix:
            return np.nan, None, np.nan, 0
        if k == 0:
            b[0] = float(np.median(data[good]))
        else:
            b = np.linalg.lstsq(design[good], data[good], rcond=None)[0]
        resid = data - (design @ b)
        sig = max(1.0, 1.4826 * float(np.median(np.abs(resid[good]))))
        good = valid & (np.abs(resid) < 3.2 * sig)
    return float(b[0]), resid, float(sig), int(good.sum())


def refine_centroid(sky_sub: np.ndarray, xy: np.ndarray, bin_fac: float = 1.0):
    u, v = (float(xy[0]) + 0.5) % 1.0 - 0.5, (float(xy[1]) + 0.5) % 1.0 - 0.5
    q = np.nan_to_num(sky_sub)
    sig_c = 9.0 / bin_fac
    rcut = 19.0 / bin_fac
    step_lim = 2.0 / bin_fac
    for _ in range(5):
        r2 = (X_GRID - u) ** 2 + (Y_GRID - v) ** 2
        w = np.exp(-r2 / (2.0 * sig_c ** 2)) * (r2 < rcut ** 2) * np.maximum(q, 0.0)
        den = float(w.sum())
        if den <= 0.0:
            break
        dx = float(np.sum(w * (X_GRID - u)) / den)
        dy = float(np.sum(w * (Y_GRID - v)) / den)
        u += float(np.clip(dx, -step_lim, step_lim))
        v += float(np.clip(dy, -step_lim, step_lim))
    return u, v


def measure_apertures(
    sky_sub: np.ndarray,
    u: float,
    v: float,
    bad_mask: np.ndarray,
    scatter: float,
    nsky: int,
    gain: float,
    fwhm_arcsec: float,
    bin_fac: float = 1.0,
):
    rr = np.hypot(X_GRID - u, Y_GRID - v)
    qq = np.nan_to_num(sky_sub)
    var0 = scatter ** 2
    fwhm_unbin = float(fwhm_arcsec) / 0.389 if np.isfinite(fwhm_arcsec) and fwhm_arcsec > 0 else 5.0
    out = {}
    ap_list = [(str(r), float(r) / bin_fac) for r in APERTURE_RADII] + [
        ("f", float(np.clip(3.5 * fwhm_unbin, 14.0, 24.0)) / bin_fac),
    ]
    for name, rad in ap_list:
        w = np.clip(rad + 0.5 - rr, 0.0, 1.0)
        flux = float((w * qq).sum())
        var = float((w ** 2 * (var0 + np.maximum(0.0, qq) / gain)).sum()) + var0 * (float(w.sum()) ** 2) / max(nsky, 1)
        out["a" + name] = flux
        out["n" + name] = float(np.sqrt(max(var, 0.0)))
        out["b" + name] = int((bad_mask & (w > 0.0)).sum())
    core = rr < (18.0 / bin_fac)
    f0 = float((qq * core).sum())
    u2 = float(np.sum(qq * core * (X_GRID - u) ** 2) / max(f0, 1.0)) * (bin_fac ** 2)
    v2 = float(np.sum(qq * core * (Y_GRID - v) ** 2) / max(f0, 1.0)) * (bin_fac ** 2)
    uv = float(np.sum(qq * core * (Y_GRID - v) * (X_GRID - u)) / max(f0, 1.0)) * (bin_fac ** 2)
    out["psf_width"] = float(np.sqrt(max(0.0, u2 + v2)))
    out["e1"] = float((u2 - v2) / max(1.0, u2 + v2))
    out["e2"] = float(2.0 * uv / max(1.0, u2 + v2))
    return out


def measure_frame(frame_id: int, phase: str, proof: str = None, field_df: pd.DataFrame = None):
    row, roster = check_allocation(frame_id, phase, proof)
    rec_path = RECEIPTS / phase / f"{frame_id}.json"
    npz_path = DATA / phase / f"{frame_id}.npz"
    rec = json.loads(rec_path.read_bytes())
    assert rec["phase"] == phase and rec["stage1_seal_sha256"] == STAGE1_SEAL
    if phase == "closed":
        assert rec["stage2_proof_sha256"] == proof
    verify_saved_stamps(npz_path, rec)
    with np.load(npz_path, allow_pickle=False) as a:
        stamps = {k: a[k] for k in a.files}

    h = rec["header"]
    assert (
        abs(
            (
                pd.to_datetime(h["DATE-OBS"], utc=True, format="ISO8601")
                - pd.to_datetime(row["DATE_OBS"], utc=True, format="ISO8601")
            ).total_seconds()
        )
        < 0.05
    )

    bin_fac = parse_bin_factor(h.get("CCDSUM"))
    st = roster.set_index("source_id").loc[stamps["sid"]].reset_index()
    st["x"] = stamps["xy"][:, 0]
    st["y"] = stamps["xy"][:, 1]

    if field_df is None:
        field_df = pd.read_csv(PROTO / "field.csv")
    cen_ra = float(roster.loc[roster["role"] == "science", "a23"].iloc[0])
    cen_dec = float(roster.loc[roster["role"] == "science", "d23"].iloc[0])
    masks = build_neighbor_masks(st, field_df, cen_ra, cen_dec, bin_fac=bin_fac)

    sat_level = float(h["SATURATE"])
    gain = float(h["GAIN"])
    fwhm = float(h["L1FWHM"]) if h.get("L1FWHM") is not None else np.nan
    r_in = SKY_INNER / bin_fac
    r_out = SKY_OUTER / bin_fac
    r_peak = 20.0 / bin_fac

    records = []
    for i, w in enumerate(st.itertuples()):
        data = stamps["data"][i].astype(float)
        bpm = stamps["bpm"][i]
        bad = (bpm != 0) | (~np.isfinite(data)) | (data > 0.85 * sat_level)
        outer = (R_GRID >= r_in) & (R_GRID < r_out) & (~bad)
        for dx, dy, r_mask in masks[i]:
            outer &= ((X_GRID - dx) ** 2 + (Y_GRID - dy) ** 2) > (r_mask ** 2)
        sky0, q, sig, nsky = estimate_sky(data, outer, bin_fac=bin_fac)
        maxpix = float(np.nanmax(data[R_GRID < r_peak]))
        entry = {
            "id": int(frame_id),
            "day": str(row["DAY_OBS"]),
            "bjd_tdb": float(row["bjd_tdb"]),
            "dt_min": float(row["dt_min"]),
            "exptime": float(row["EXPTIME"]),
            "bin_fac": bin_fac,
            "phase": phase,
            "sid": int(w.source_id),
            "role": str(w.role),
            "x": float(w.x),
            "y": float(w.y),
            "sep": float(w.sep_arcsec),
            "mag": float(w.phot_g_mean_mag),
            "bp_rp": float(w.bp_rp),
            "maxpix": maxpix,
            "sat_frac": maxpix / sat_level,
            "saturate": sat_level,
            "gain": gain,
            "fwhm": fwhm,
            "airmass": float(h["AIRMASS"]),
            "sky": sky0,
            "sky_n": nsky,
            "sky_rms": sig,
            "neigh": len(masks[i]),
        }
        if nsky > 0 and q is not None:
            u, v = refine_centroid(q, stamps["xy"][i], bin_fac=bin_fac)
            entry["dx"] = float((u - ((w.x + 0.5) % 1.0 - 0.5)) * bin_fac)
            entry["dy"] = float((v - ((w.y + 0.5) % 1.0 - 0.5)) * bin_fac)
            entry.update(measure_apertures(q, u, v, bad, sig, nsky, gain, fwhm, bin_fac=bin_fac))
        records.append(entry)
    return pd.DataFrame(records)


def measure_phase(phase: str, proof: str = None) -> pd.DataFrame:
    fids = json.loads((PROTO / "frame_ids.json").read_bytes())
    ids = fids["train_ids"] if phase == "train" else fids["closed_ids"]
    field_df = pd.read_csv(PROTO / "field.csv")
    dfs = [measure_frame(fid, phase, proof, field_df=field_df) for fid in ids]
    return pd.concat(dfs, ignore_index=True)


if __name__ == "__main__":
    assert __debug__
    phase = sys.argv[1]
    proof = sys.argv[2] if len(sys.argv) > 2 else None
    df = measure_phase(phase, proof)
    out = DATA / f"{phase}_phot.csv.gz"
    df.to_csv(out, index=False)
    targ = df[df["role"] == "science"]
    print(f"Measured {phase}: rows={len(df)} frames={df['id'].nunique()} rss={peak_rss_mb():.1f}MB")
    print(
        targ[["id", "day", "bin_fac", "fwhm", "airmass", "maxpix", "sat_frac", "b20", "a20", "n20", "sky", "sky_n"]]
        .to_string(index=False)
    )
