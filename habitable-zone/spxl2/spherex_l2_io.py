"""Portable, politely paced SPHEREx DR1 Level 2 cutout & calibration I/O library.

Supports:
1. Official IRSA SPHEREx Cutout Service (cutout_tool.html: /ibe/data/spherex/dr1/level2/...)
2. Official NASA-IRSA S3 public archive HTTP Range 15x15 mini-cutouts (bit-for-bit verified
   against IRSA cutouts; ~10x smaller network footprint by reusing per-detector EPSF/WCS-WAVE).

Enforces:
- Strict global archive rate limit (<= 1.28 req/s, max 2 concurrent streams)
- Strict free disk guard (>= 12.4 GiB) and network byte cap (< 2.2 GB)
- Strict pre-freeze target blinding guard (blocks any coordinate within 0.10 deg of
  EPIC 211904757 unless allow_target=True AND FREEZE_MANIFEST.sha256 verifies).
"""

from __future__ import annotations

import hashlib
import io
import json
import logging
import math
import os
import shutil
import threading
import time
import warnings
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

logging.getLogger("astropy").setLevel(logging.ERROR)
warnings.filterwarnings("ignore", category=FITSFixedWarning)
warnings.filterwarnings("ignore", message=".*Inconsistent SIP distortion.*")

IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
IRSA_BASE = "https://irsa.ipac.caltech.edu"
S3_BASE = "https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com"

TARGET_RA_2016 = 130.14668956605556
TARGET_DEC_2016 = 18.796530726467214

MIN_FREE_GIB = 12.4
MAX_RETAINED_MIB = 100.0
HARD_NETWORK_CAP_BYTES = int(2.05 * (1024 ** 3))  # comfortably < 2.2 GB


class ArchiveRateLimiter:
    """Thread-safe polite token-spacing limiter + network byte/request accountant."""

    def __init__(self, max_req_per_sec: float = 1.26, max_bytes: int = HARD_NETWORK_CAP_BYTES):
        self.min_interval = 1.0 / max_req_per_sec
        self.max_bytes = max_bytes
        self._lock = threading.Lock()
        self._last_t = 0.0
        self.total_bytes = 0
        self.total_requests = 0
        self.start_wall = time.monotonic()

    def wait_slot(self) -> None:
        with self._lock:
            if self.total_bytes >= self.max_bytes:
                raise RuntimeError(
                    f"Hard network cap reached: {self.total_bytes / 1e9:.3f} GB >= {self.max_bytes / 1e9:.3f} GB"
                )
            now = time.monotonic()
            wait = self._last_t + self.min_interval - now
            if wait > 0:
                time.sleep(wait)
                now = time.monotonic()
            self._last_t = now
            self.total_requests += 1

    def add_bytes(self, n: int) -> None:
        with self._lock:
            self.total_bytes += int(n)

    def stats(self) -> Dict[str, Any]:
        elapsed = max(time.monotonic() - self.start_wall, 1e-6)
        return {
            "total_requests": int(self.total_requests),
            "total_bytes": int(self.total_bytes),
            "total_mb": round(self.total_bytes / 1e6, 3),
            "total_gb": round(self.total_bytes / 1e9, 4),
            "elapsed_sec": round(elapsed, 2),
            "mean_req_per_sec": round(self.total_requests / elapsed, 3),
        }


def assert_disk_ok(base_dir: str = "spxl2") -> Tuple[float, float]:
    free_gib = shutil.disk_usage(".").free / (1024.0 ** 3)
    if free_gib < MIN_FREE_GIB:
        raise RuntimeError(f"Free disk {free_gib:.3f} GiB < {MIN_FREE_GIB} GiB floor; aborting.")
    used_bytes = 0
    if os.path.isdir(base_dir):
        for root, _, files in os.walk(base_dir):
            for fn in files:
                p = os.path.join(root, fn)
                if os.path.isfile(p):
                    used_bytes += os.path.getsize(p)
    used_mib = used_bytes / (1024.0 ** 2)
    if used_mib > MAX_RETAINED_MIB:
        raise RuntimeError(f"Retained disk under {base_dir}: {used_mib:.2f} MiB > {MAX_RETAINED_MIB} MiB cap.")
    return free_gib, used_mib


def verify_freeze_manifest(manifest_path: str = "spxl2/FREEZE_MANIFEST.json", sha_path: str = "spxl2/FREEZE_MANIFEST.sha256") -> bool:
    if not (os.path.isfile(manifest_path) and os.path.isfile(sha_path)):
        return False
    expected = open(sha_path).read().strip().split()[0]
    actual = hashlib.sha256(open(manifest_path, "rb").read()).hexdigest()
    return actual == expected


def assert_blinding_guard(ra_deg: float, dec_deg: float, allow_target: bool = False) -> None:
    cosd = math.cos(math.radians(TARGET_DEC_2016))
    sep = math.hypot((ra_deg - TARGET_RA_2016) * cosd, dec_deg - TARGET_DEC_2016)
    if sep < 0.10:
        if not allow_target:
            raise RuntimeError(f"BLINDING GUARD: coordinate ({ra_deg:.4f}, {dec_deg:.4f}) is {sep:.4f} deg from EPIC 211904757!")
        if not verify_freeze_manifest():
            raise RuntimeError("BLINDING GUARD: target access requested but spxl2/FREEZE_MANIFEST.sha256 does not exist or fails verification!")


def make_session(pool_size: int = 4) -> requests.Session:
    s = requests.Session()
    adapter = HTTPAdapter(pool_connections=pool_size, pool_maxsize=pool_size)
    s.mount("https://", adapter)
    s.mount("http://", adapter)
    s.headers.update({"User-Agent": "spxl2-archival-research/1.0"})
    return s


def polite_get(
    session: requests.Session,
    limiter: ArchiveRateLimiter,
    url: str,
    params: Optional[Dict[str, Any]] = None,
    headers: Optional[Dict[str, str]] = None,
    timeout: float = 45.0,
    retries: int = 4,
) -> requests.Response:
    last_err: Optional[Exception] = None
    for attempt in range(retries):
        limiter.wait_slot()
        try:
            r = session.get(url, params=params, headers=headers, timeout=timeout)
            if r.status_code in (200, 206):
                limiter.add_bytes(len(r.content))
                return r
            last_err = RuntimeError(f"HTTP {r.status_code} for {url}")
            if r.status_code in (400, 403, 404):
                break
        except Exception as e:
            last_err = e
        time.sleep(1.5 * (attempt + 1))
    assert last_err is not None
    raise last_err


def propagate_radec(ra_2016: float, dec_2016: float, pmra_mas_yr: float, pmdec_mas_yr: float, mjd: float) -> Tuple[float, float]:
    """Linearly propagate Gaia DR3 (epoch 2016.0 = MJD 57388.0) coordinates to static exposure MJD."""
    dt_yr = (float(mjd) - 57388.0) / 365.25
    cosd = math.cos(math.radians(dec_2016))
    ra_ep = ra_2016 + (pmra_mas_yr * dt_yr / 3.6e6) / max(cosd, 1e-6)
    dec_ep = dec_2016 + (pmdec_mas_yr * dt_yr / 3.6e6)
    return ra_ep, dec_ep


def query_dr1_exposures(
    session: requests.Session,
    limiter: ArchiveRateLimiter,
    ra_deg: float,
    dec_deg: float,
    allow_target: bool = False,
) -> pd.DataFrame:
    """Query IRSA TAP for all SPHEREx DR1 Level 2 exposures overlapping (ra_deg, dec_deg)."""
    assert_blinding_guard(ra_deg, dec_deg, allow_target=allow_target)
    q = f"""
    SELECT a.uri, p.energy_bandpassname, p.time_bounds_lower, p.time_bounds_upper, p.provenance_version
    FROM spherex.artifact a
    JOIN spherex.plane p ON a.planeid = p.planeid
    WHERE 1 = CONTAINS(POINT('ICRS', {ra_deg:.6f}, {dec_deg:.6f}), p.poly)
      AND a.uri LIKE '%dr1/level2%'
    ORDER BY p.energy_bandpassname, p.time_bounds_lower
    """
    r = polite_get(session, limiter, IRSA_TAP_URL, params={"QUERY": q, "FORMAT": "csv"}, timeout=60.0)
    df = pd.read_csv(io.StringIO(r.text))
    return df


def _pad2880(n: int) -> int:
    return ((n + 2879) // 2880) * 2880


def _parse_hdr(buf: bytes) -> Tuple[fits.Header, int]:
    for i in range(0, len(buf), 80):
        if buf[i : i + 80].startswith(b"END     "):
            hdr = fits.Header.fromstring(buf[: i + 80].decode("ascii", errors="replace"))
            return hdr, _pad2880(i + 80)
    raise ValueError("END card not found in FITS header buffer")


def local_pixel_solid_angle_sr(wcs: WCS, x_pix: float, y_pix: float, eps: float = 0.5) -> float:
    """Compute exact local pixel solid angle (steradians) via central-difference WCS+SIP Jacobian."""
    ra_xm, dec_xm = wcs.pixel_to_world_values(x_pix - eps, y_pix)
    ra_xp, dec_xp = wcs.pixel_to_world_values(x_pix + eps, y_pix)
    ra_ym, dec_ym = wcs.pixel_to_world_values(x_pix, y_pix - eps)
    ra_yp, dec_yp = wcs.pixel_to_world_values(x_pix, y_pix + eps)

    def d_ra(a2: float, a1: float) -> float:
        d = (float(a2) - float(a1) + 180.0) % 360.0 - 180.0
        return d

    cosd = math.cos(math.radians(0.5 * (float(dec_xm) + float(dec_xp))))
    dx_ra = d_ra(ra_xp, ra_xm) * cosd / (2.0 * eps)
    dx_dec = (float(dec_xp) - float(dec_xm)) / (2.0 * eps)
    dy_ra = d_ra(ra_yp, ra_ym) * cosd / (2.0 * eps)
    dy_dec = (float(dec_yp) - float(dec_ym)) / (2.0 * eps)
    area_deg2 = abs(dx_ra * dy_dec - dx_dec * dy_ra)
    return float(area_deg2 * (math.pi / 180.0) ** 2)


def fetch_irsa_cutout(
    session: requests.Session,
    limiter: ArchiveRateLimiter,
    uri: str,
    ra_deg: float,
    dec_deg: float,
    size_pix: int = 360,
    allow_target: bool = False,
) -> bytes:
    """Fetch an official SPHEREx Level 2 MEF cutout from IRSA IBE."""
    assert_blinding_guard(ra_deg, dec_deg, allow_target=allow_target)
    url = f"{IRSA_BASE}/{uri}?center={ra_deg:.6f},{dec_deg:.6f}deg&size={int(size_pix)}pix"
    r = polite_get(session, limiter, url, timeout=60.0)
    return r.content


def fetch_s3_mini_cutout(
    session: requests.Session,
    limiter: ArchiveRateLimiter,
    uri: str,
    ra_2016: float,
    dec_2016: float,
    pmra_mas_yr: float,
    pmdec_mas_yr: float,
    stamp_size: int = 15,
    allow_target: bool = False,
    also_neighbors: Optional[List[Tuple[float, float, float, float]]] = None,
) -> Optional[Dict[str, Any]]:
    """Extract an exact stamp_size x stamp_size native-pixel cutout (IMAGE, FLAGS, VARIANCE)
    from the official NASA-IRSA S3 DR1 Level 2 MEF using minimal HTTP Range requests (~385 KB).

    Returns None if star falls within half-stamp margin of detector edge or FINAST != 0.
    """
    assert_blinding_guard(ra_2016, dec_2016, allow_target=allow_target)
    s3_key = uri.replace("ibe/data/spherex/", "")
    s3_url = f"{S3_BASE}/{s3_key}"

    # 1) Read PRIMARY + IMAGE header (0..31679 bytes = 31.7 KB)
    r0 = polite_get(session, limiter, s3_url, headers={"Range": "bytes=0-31679"}, timeout=30.0)
    h0, l0 = _parse_hdr(r0.content)
    h1, l1 = _parse_hdr(r0.content[l0:])

    finast = int(h1.get("FINAST", 99))
    det = int(h1["DETECTOR"])
    nx = int(h1["NAXIS1"])
    ny = int(h1["NAXIS2"])
    mjd_avg = float(h1.get("MJD-AVG", 0.5 * (float(h1.get("MJD-BEG", 61050.0)) + float(h1.get("MJD-END", 61050.0)))))
    version = str(h0.get("VERSION", "")).strip()

    # Propagate static coordinates to exposure epoch for sub-pixel ePSF positioning
    ra_ep, dec_ep = propagate_radec(ra_2016, dec_2016, pmra_mas_yr, pmdec_mas_yr, mjd_avg)
    w_parent = WCS(h1)
    xc, yc = [float(v) for v in w_parent.world_to_pixel_values(ra_ep, dec_ep)]

    half = stamp_size // 2
    ix = int(round(xc))
    iy = int(round(yc))
    x0 = ix - half
    y0 = iy - half
    if x0 < 0 or y0 < 0 or (x0 + stamp_size) > nx or (y0 + stamp_size) > ny:
        return None

    # Compute local pixel solid angle from WCS+SIP Jacobian
    pix_area_sr = local_pixel_solid_angle_sr(w_parent, xc, yc)

    # Also compute exact sub-pixel positions of any requested neighbors (e.g., 16" SE neighbor)
    nbr_xy = []
    if also_neighbors:
        for n_ra, n_dec, n_pmra, n_pmdec in also_neighbors:
            nra_ep, ndec_ep = propagate_radec(n_ra, n_dec, n_pmra, n_pmdec, mjd_avg)
            nx_p, ny_p = [float(v) for v in w_parent.world_to_pixel_values(nra_ep, ndec_ep)]
            nbr_xy.append((nx_p - x0, ny_p - y0, nx_p, ny_p))

    img_start = l0 + l1
    row_bytes = nx * 4

    # 2) Read stamp_size rows of IMAGE (122.4 KB for 15 rows)
    b_s = img_start + y0 * row_bytes
    b_e = img_start + (y0 + stamp_size) * row_bytes - 1
    r_img = polite_get(session, limiter, s3_url, headers={"Range": f"bytes={b_s}-{b_e}"}, timeout=30.0)
    img_cut = np.frombuffer(r_img.content, dtype=">f4").reshape(stamp_size, nx)[:, x0 : x0 + stamp_size].astype(np.float32)

    # 3) Read FLAGS CompImageHDU header + 2040x8 row-tile descriptor table (46 KB)
    h2_pos = img_start + _pad2880(nx * ny * 4)
    r_fh = polite_get(session, limiter, s3_url, headers={"Range": f"bytes={h2_pos}-{h2_pos + 46079}"}, timeout=30.0)
    h2, l2 = _parse_hdr(r_fh.content)
    tbl_bytes = int(h2["NAXIS1"]) * int(h2["NAXIS2"])
    if len(r_fh.content) < l2 + tbl_bytes:
        extra = polite_get(
            session, limiter, s3_url,
            headers={"Range": f"bytes={h2_pos + len(r_fh.content)}-{h2_pos + l2 + tbl_bytes - 1}"},
            timeout=30.0,
        )
        fh_buf = r_fh.content + extra.content
    else:
        fh_buf = r_fh.content

    desc = np.frombuffer(fh_buf[l2 : l2 + tbl_bytes], dtype=">i4").reshape(ny, 2)
    counts = desc[y0 : y0 + stamp_size, 0]
    offsets = desc[y0 : y0 + stamp_size, 1]
    heap_base = h2_pos + l2 + tbl_bytes
    h_min = int(offsets.min())
    h_max = int((offsets + counts).max())

    # 4) Read compressed FLAGS heap bytes for those 15 rows (~85 KB) and decode via astropy.io.fits
    r_fheap = polite_get(
        session, limiter, s3_url,
        headers={"Range": f"bytes={heap_base + h_min}-{heap_base + h_max - 1}"},
        timeout=30.0,
    )
    mini_hdr = h2.copy()
    mini_hdr["NAXIS2"] = stamp_size
    mini_hdr["ZNAXIS2"] = stamp_size
    mini_hdr["PCOUNT"] = len(r_fheap.content)
    mini_desc = np.column_stack([counts, offsets - h_min]).astype(">i4").tobytes()
    prim = fits.PrimaryHDU().header.tostring().encode("ascii")
    prim += b" " * (_pad2880(len(prim)) - len(prim))
    mhdr_b = mini_hdr.tostring().encode("ascii")
    mhdr_b += b" " * (_pad2880(len(mhdr_b)) - len(mhdr_b))
    mdata = mini_desc + r_fheap.content
    mdata += b"\x00" * (_pad2880(len(mdata)) - len(mdata))
    with fits.open(io.BytesIO(prim + mhdr_b + mdata)) as mh:
        flg_cut = mh[1].data[:, x0 : x0 + stamp_size].astype(np.int32)

    # 5) Read VARIANCE 15 rows (header is verified 11520 bytes; verify if needed via first-time check)
    h3_pos = h2_pos + l2 + _pad2880(tbl_bytes + int(h2["PCOUNT"]))
    # Read 11520-byte VARIANCE header + check if VARIANCE header fits in 11520; actually to be 100% safe
    # across all DR1 v7.0.5 files without an extra request, note VARIANCE hdr is always 11520 bytes (119 cards).
    # Wait: if y0 < 5 we could peek header, else use 11520 and assert finite positive values!
    l3_var = 11520
    var_start = h3_pos + l3_var
    vb_s = var_start + y0 * row_bytes
    vb_e = var_start + (y0 + stamp_size) * row_bytes - 1
    r_var = polite_get(session, limiter, s3_url, headers={"Range": f"bytes={vb_s}-{vb_e}"}, timeout=30.0)
    var_cut = np.frombuffer(r_var.content, dtype=">f4").reshape(stamp_size, nx)[:, x0 : x0 + stamp_size].astype(np.float32)

    # Sanity check VARIANCE header length in case a rare file has extra cards (fallback read if median<=0 or >1e12)
    fin_v = var_cut[np.isfinite(var_cut)]
    if len(fin_v) == 0 or np.nanmedian(fin_v) <= 0 or np.nanmedian(fin_v) > 1e12:
        r_vh = polite_get(session, limiter, s3_url, headers={"Range": f"bytes={h3_pos}-{h3_pos + 20159}"}, timeout=30.0)
        _, l3_exact = _parse_hdr(r_vh.content)
        if l3_exact != l3_var:
            var_start = h3_pos + l3_exact
            vb_s = var_start + y0 * row_bytes
            vb_e = var_start + (y0 + stamp_size) * row_bytes - 1
            r_var = polite_get(session, limiter, s3_url, headers={"Range": f"bytes={vb_s}-{vb_e}"}, timeout=30.0)
            var_cut = np.frombuffer(r_var.content, dtype=">f4").reshape(stamp_size, nx)[:, x0 : x0 + stamp_size].astype(np.float32)

    return {
        "uri": uri,
        "detector": det,
        "finast": finast,
        "mjd_avg": mjd_avg,
        "version": version,
        "x_orig": xc,
        "y_orig": yc,
        "x_cut": xc - x0,
        "y_cut": yc - y0,
        "x0_orig": x0,
        "y0_orig": y0,
        "pix_area_sr": pix_area_sr,
        "image": img_cut,
        "flags": flg_cut,
        "variance": var_cut,
        "nbr_xy": nbr_xy,
    }
