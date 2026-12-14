"""Portable HTTP Range-request sub-cube reader for SPHEREx DR1 All-Sky Cubes.

Strictly reads ONLY the official public coadded SPHEREx DR1 Spectral All-Sky
Cube (DOI: 10.26131/IRSA679, HEALPix Order-5 NESTED 512x512x102 FITS cubes).
Never accesses individual Level 2 exposures or time-resolved products.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import io
import math
import threading
import time
from typing import Dict, Tuple, Optional

import numpy as np
import requests
from requests.adapters import HTTPAdapter
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u

HIPS_S3_BASE = "https://nasa-irsa-spherex.s3.amazonaws.com/dr1/hips5_cube/hips_20261026"
HIPS_IRSA_BASE = "https://irsa.ipac.caltech.edu/ibe/data/spherex/dr1/hips5_cube/hips_20261026"

# Blank dichroic planes (0-based indices 50 and 51: D3:17 and D4:01)
BLANK_PLANES = frozenset({50, 51})

# Global network byte counter for resource accounting
NETWORK_BYTES_TRANSFERRED = 0
_NET_LOCK = threading.Lock()


def make_session(pool_size: int = 12) -> requests.Session:
    s = requests.Session()
    adapter = HTTPAdapter(pool_connections=pool_size, pool_maxsize=pool_size)
    s.mount("https://", adapter)
    s.mount("http://", adapter)
    return s


def _xy2pix_nest(ix: int, iy: int) -> int:
    """Interleave bits of ix, iy to form NESTED pixel index within a base face."""
    res = 0
    for bit in range(16):
        res |= ((ix >> bit) & 1) << (2 * bit)
        res |= ((iy >> bit) & 1) << (2 * bit + 1)
    return res


def radec_to_healpix_nest(ra_deg: float, dec_deg: float, order: int = 5) -> int:
    """Pure-Python Gorski et al. (2005) HEALPix NESTED pixel index for (RA, Dec) in deg."""
    nside = 1 << order
    phi = math.radians(ra_deg % 360.0)
    z = math.sin(math.radians(dec_deg))
    za = abs(z)
    tt = (phi / (0.5 * math.pi)) % 4.0  # in [0, 4)

    if za <= 2.0 / 3.0:
        # Equatorial region
        temp1 = nside * (0.5 + tt)
        temp2 = nside * z * 0.75
        jp = int(temp1 - temp2)  # ascending edge line index
        jm = int(temp1 + temp2)  # descending edge line index
        ifp = jp // nside
        ifm = jm // nside
        if ifp == ifm:
            face_num = (ifp % 4) + 4
        elif ifp < ifm:
            face_num = ifp % 4
        else:
            face_num = (ifm % 4) + 8
        ix = jm & (nside - 1)
        iy = nside - (jp & (nside - 1)) - 1
    else:
        # Polar caps
        ntt = min(int(tt), 3)
        tp = tt - ntt
        tmp = nside * math.sqrt(3.0 * (1.0 - za))
        jp = int(tp * tmp)
        jm = int((1.0 - tp) * tmp)
        jp = min(jp, nside - 1)
        jm = min(jm, nside - 1)
        if z >= 0:
            face_num = ntt
            ix = nside - jm - 1
            iy = nside - jp - 1
        else:
            face_num = ntt + 8
            ix = jp
            iy = jm

    return face_num * (nside * nside) + _xy2pix_nest(ix, iy)


def cube_url_for_ipix(ipix: int, order: int = 5, use_s3: bool = True) -> str:
    dirid = (ipix // 10000) * 10000
    base = HIPS_S3_BASE if use_s3 else HIPS_IRSA_BASE
    return f"{base}/Norder{order}/Dir{dirid}/Npix{ipix}_cube.fits"


def _pad2880(n: int) -> int:
    return ((n + 2879) // 2880) * 2880


def _http_range_get(
    session: requests.Session,
    url: str,
    start: int,
    end: int,
    timeout: float = 25.0,
    retries: int = 3,
) -> bytes:
    global NETWORK_BYTES_TRANSFERRED
    headers = {"Range": f"bytes={start}-{end}"}
    last_err = None
    for attempt in range(retries):
        try:
            r = session.get(url, headers=headers, timeout=timeout)
            if r.status_code in (200, 206):
                with _NET_LOCK:
                    NETWORK_BYTES_TRANSFERRED += len(r.content)
                return r.content
            last_err = RuntimeError(f"HTTP {r.status_code} for {url} range {start}-{end}")
        except Exception as e:
            last_err = e
        time.sleep(0.5 * (attempt + 1))
    raise last_err


def _parse_header_bytes(buf: bytes) -> Tuple[fits.Header, int]:
    """Parse FITS header starting at offset 0 of buf; return (Header, padded_hdr_bytes)."""
    for i in range(0, len(buf), 80):
        card = buf[i : i + 80]
        if card.startswith(b"END     "):
            hdr_bytes = _pad2880(i + 80)
            hdr = fits.Header.fromstring(buf[: i + 80].decode("ascii", errors="replace"))
            return hdr, hdr_bytes
    raise ValueError("END card not found in FITS header buffer")


def inspect_cube_layout(session: requests.Session, url: str) -> Dict:
    """Read PRIMARY, IMAGE, NHITS, FLAGS headers and SPECTRAL_CHANNELS table (~30 KB total)."""
    # Primary + IMAGE header lie in first 11520 bytes (verified: 2880 + 5760 = 8640)
    head_buf = _http_range_get(session, url, 0, 14399)
    primary_hdr, p_len = _parse_header_bytes(head_buf)
    img_hdr, img_hlen = _parse_header_bytes(head_buf[p_len:])

    nx = int(img_hdr["NAXIS1"])
    ny = int(img_hdr["NAXIS2"])
    nz = int(img_hdr["NAXIS3"])
    img_data_start = p_len + img_hlen
    plane_bytes = nx * ny * 4
    cube_data_bytes = _pad2880(nx * ny * nz * 4)

    # Walk HDU 2 (NHITS) and HDU 3 (FLAGS) headers
    nhits_pos = img_data_start + cube_data_bytes
    nhits_buf = _http_range_get(session, url, nhits_pos, nhits_pos + 11519)
    nhits_hdr, nhits_hlen = _parse_header_bytes(nhits_buf)
    nhits_data_start = nhits_pos + nhits_hlen

    flags_pos = nhits_data_start + cube_data_bytes
    flags_buf = _http_range_get(session, url, flags_pos, flags_pos + 14399)
    flags_hdr, flags_hlen = _parse_header_bytes(flags_buf)
    flags_data_start = flags_pos + flags_hlen

    spec_pos = flags_data_start + cube_data_bytes
    # Fetch SPECTRAL_CHANNELS + WCS-WAVE tail
    tail_buf = _http_range_get(session, url, spec_pos, spec_pos + 14399)
    phdu = fits.PrimaryHDU()
    bio = io.BytesIO()
    phdu.writeto(bio)
    bio.write(tail_buf)
    bio.seek(0)
    with fits.open(bio) as hdul:
        sc = hdul[1].data
        spectral_channels = {
            col: np.asarray(sc[col]) for col in hdul[1].columns.names
        }

    return {
        "url": url,
        "primary_hdr": primary_hdr,
        "image_hdr": img_hdr,
        "nhits_hdr": nhits_hdr,
        "flags_hdr": flags_hdr,
        "nx": nx,
        "ny": ny,
        "nz": nz,
        "plane_bytes": plane_bytes,
        "image_data_start": img_data_start,
        "nhits_data_start": nhits_data_start,
        "flags_data_start": flags_data_start,
        "spectral_channels": spectral_channels,
    }


def make_celestial_wcs(img_hdr: fits.Header) -> WCS:
    """Build a 2D celestial WCS from the 3D SPHEREx cube header (avoiding -TAB axis 3)."""
    h2 = fits.Header()
    keep_exact = {
        "NAXIS1", "NAXIS2", "CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2",
        "CDELT1", "CDELT2", "CUNIT1", "CUNIT2", "CTYPE1", "CTYPE2",
        "PC1_1", "PC1_2", "PC2_1", "PC2_2", "PV2_1", "PV2_2",
        "LONPOLE", "LATPOLE", "RADESYS", "MJDREF",
    }
    h2["NAXIS"] = 2
    h2["WCSAXES"] = 2
    for k in keep_exact:
        if k in img_hdr:
            h2[k] = img_hdr[k]
    return WCS(h2)


def extract_subcube_cutout(
    ra_deg: float,
    dec_deg: float,
    half_size: int = 5,
    fetch_nhits: bool = True,
    fetch_flags: bool = True,
    session: Optional[requests.Session] = None,
    use_s3: bool = True,
    io_workers: int = 8,
    blind_exclude_target: bool = True,
) -> Dict:
    """Extract a (102, 2*half_size+1, 2*half_size+1) subcube around (ra_deg, dec_deg).

    Uses pure HTTP byte-range requests on the uncompressed FITS cube so only the
    needed row strips are transferred (~2.3 MB for IMAGE with half_size=5).
    """
    if blind_exclude_target:
        # Strict blinding guard: forbid querying within 0.5 deg of EPIC 211904757
        d_ra = (ra_deg - 130.14671) * math.cos(math.radians(18.7965))
        d_dec = dec_deg - 18.79649
        if math.hypot(d_ra, d_dec) < 0.5:
            raise RuntimeError("BLINDING GUARD: target sky region blocked before test design freeze!")

    own_session = session is None
    if own_session:
        session = make_session(pool_size=max(12, io_workers + 2))

    try:
        ipix = radec_to_healpix_nest(ra_deg, dec_deg, order=5)
        url = cube_url_for_ipix(ipix, order=5, use_s3=use_s3)
        layout = inspect_cube_layout(session, url)

        wcs_cel = make_celestial_wcs(layout["image_hdr"])
        coord = SkyCoord(ra_deg * u.deg, dec_deg * u.deg, frame="icrs")
        x_f, y_f = wcs_cel.world_to_pixel(coord)
        x_f, y_f = float(x_f), float(y_f)

        nx, ny, nz = layout["nx"], layout["ny"], layout["nz"]
        if not (0 <= x_f < nx and 0 <= y_f < ny):
            raise ValueError(
                f"Coordinate ({ra_deg:.6f}, {dec_deg:.6f}) mapped to ({x_f:.2f}, {y_f:.2f}) "
                f"outside Npix{ipix} ({nx}x{ny})"
            )

        xc = int(round(x_f))
        yc = int(round(y_f))
        x0 = max(0, xc - half_size)
        x1 = min(nx, xc + half_size + 1)
        y0 = max(0, yc - half_size)
        y1 = min(ny, yc + half_size + 1)
        w_sub = x1 - x0
        h_sub = y1 - y0

        # Compute local pixel scale (arcsec/pix) as sqrt(solid angle) per IRSA tutorial
        c0, c1, c2 = wcs_cel.pixel_to_world([x_f, x_f + 1.0, x_f], [y_f, y_f, y_f + 1.0])
        dlon1, dlat1 = c0.spherical_offsets_to(c1)
        dlon2, dlat2 = c0.spherical_offsets_to(c2)
        pix_area_sr = abs((dlon1 * dlat2 - dlat1 * dlon2).to_value(u.sr))
        pixscale_arcsec = math.sqrt(pix_area_sr) * (180.0 / math.pi) * 3600.0

        jac_arcsec = np.array([
            [dlon1.to_value(u.arcsec), dlon2.to_value(u.arcsec)],
            [dlat1.to_value(u.arcsec), dlat2.to_value(u.arcsec)],
        ], dtype=np.float64)

        img_sub = np.full((nz, h_sub, w_sub), np.nan, dtype=np.float32)
        nhits_sub = np.zeros((nz, h_sub, w_sub), dtype=np.int32) if fetch_nhits else None
        flags_sub = np.zeros((nz, h_sub, w_sub), dtype=np.int32) if fetch_flags else None

        row_bytes = nx * 4
        strip_start_in_plane = y0 * row_bytes
        strip_nbytes = h_sub * row_bytes
        plane_bytes = layout["plane_bytes"]

        def _fetch_plane(z: int):
            off = layout["image_data_start"] + z * plane_bytes + strip_start_in_plane
            raw = _http_range_get(session, url, off, off + strip_nbytes - 1)
            img_p = np.frombuffer(raw, dtype=">f4").reshape(h_sub, nx)[:, x0:x1].copy()
            nh_p = None
            fl_p = None
            if fetch_nhits:
                off_n = layout["nhits_data_start"] + z * plane_bytes + strip_start_in_plane
                raw_n = _http_range_get(session, url, off_n, off_n + strip_nbytes - 1)
                nh_p = np.frombuffer(raw_n, dtype=">i4").reshape(h_sub, nx)[:, x0:x1].copy()
            if fetch_flags:
                off_f = layout["flags_data_start"] + z * plane_bytes + strip_start_in_plane
                raw_f = _http_range_get(session, url, off_f, off_f + strip_nbytes - 1)
                fl_p = np.frombuffer(raw_f, dtype=">i4").reshape(h_sub, nx)[:, x0:x1].copy()
            return z, img_p, nh_p, fl_p

        active_z = [z for z in range(nz) if z not in BLANK_PLANES]
        if io_workers > 1:
            with ThreadPoolExecutor(max_workers=io_workers) as ex:
                for z, img_p, nh_p, fl_p in ex.map(_fetch_plane, active_z):
                    img_sub[z] = img_p
                    if fetch_nhits:
                        nhits_sub[z] = nh_p
                    if fetch_flags:
                        flags_sub[z] = fl_p
        else:
            for z in active_z:
                z, img_p, nh_p, fl_p = _fetch_plane(z)
                img_sub[z] = img_p
                if fetch_nhits:
                    nhits_sub[z] = nh_p
                if fetch_flags:
                    flags_sub[z] = fl_p

        return {
            "ipix": int(ipix),
            "url": url,
            "ra_deg": float(ra_deg),
            "dec_deg": float(dec_deg),
            "x_tile": x_f,
            "y_tile": y_f,
            "x0": x0,
            "x1": x1,
            "y0": y0,
            "y1": y1,
            "x_sub": x_f - x0,
            "y_sub": y_f - y0,
            "pix_area_sr": float(pix_area_sr),
            "pixscale_arcsec": float(pixscale_arcsec),
            "jac_arcsec": jac_arcsec,
            "mjd_beg": float(layout["primary_hdr"].get("MJD-BEG", np.nan)),
            "mjd_end": float(layout["primary_hdr"].get("MJD-END", np.nan)),
            "date_beg": str(layout["primary_hdr"].get("DATE-BEG", "")),
            "date_end": str(layout["primary_hdr"].get("DATE-END", "")),
            "version": str(layout["primary_hdr"].get("VERSION", "")),
            "image": img_sub,
            "nhits": nhits_sub,
            "flags": flags_sub,
            "spectral_channels": layout["spectral_channels"],
            "wcs_header_str": layout["image_hdr"].tostring(),
        }
    finally:
        if own_session:
            session.close()
