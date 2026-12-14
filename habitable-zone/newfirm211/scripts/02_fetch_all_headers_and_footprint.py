"""
Step 2: Header-only (ZERO pixel downloads) 4-chip footprint, seeing, airmass,
exposure, and saturation-budget audit for ALL 78 candidate 2015-03-09 NEWFIRM
2015A-0048 instcal exposures (plus 2015-03-07 miss verification).
Strips any personal email keywords before saving parsed header JSON.
"""
from __future__ import annotations

import html as htmllib
import json
import math
import re
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

sys.path.insert(0, str(Path(__file__).resolve().parent))
import net_guard

RAW_META = Path("newfirm211/raw_meta")
STRIP_KEYS = {"NOCPIE", "NOCAOE", "NOCOAE", "OBSERVER", "TELOP", "DTPIAFFL"}

# Target Gaia DR4 parameters (read-only from cfh2000/data/gaia_dr4_locked_summary.json)
TGT_RA_2017_5 = 130.14671082072243
TGT_DEC_2017_5 = 18.796492301973693
TGT_PLX_MAS = 12.590340666508022
TGT_PMRA_MASYR = 48.2784432323149
TGT_PMDEC_MASYR = -92.23222284471991
TGT_J = 12.038
TGT_H = 11.450
TGT_K = 11.249


def propagate_target_icrs(mjd_utc: float) -> tuple[float, float]:
    """Propagate target from Gaia DR4 J2017.5 TCB (MJD 57936.375) to mjd_utc with PM + parallax."""
    t_obs = Time(mjd_utc, format="mjd", scale="utc")
    t_ref = Time(2017.5, format="jyear", scale="tcb")  # MJD 57936.375 TCB
    dt_yr = (t_obs.tcb.mjd - t_ref.tcb.mjd) / 365.25

    ra0 = math.radians(TGT_RA_2017_5)
    dec0 = math.radians(TGT_DEC_2017_5)
    # Unit vector and tangent basis
    u_ra = np.array([-math.sin(ra0), math.cos(ra0), 0.0])
    u_dec = np.array([-math.sin(dec0) * math.cos(ra0), -math.sin(dec0) * math.sin(ra0), math.cos(dec0)])
    # Earth barycentric vector in AU
    eb = get_body_barycentric("earth", t_obs)
    b_au = np.array([eb.x.to_value("au"), eb.y.to_value("au"), eb.z.to_value("au")])
    pf_ra = float(np.dot(b_au, u_ra))
    pf_dec = float(np.dot(b_au, u_dec))

    d_xi_mas = TGT_PMRA_MASYR * dt_yr + TGT_PLX_MAS * pf_ra
    d_eta_mas = TGT_PMDEC_MASYR * dt_yr + TGT_PLX_MAS * pf_dec
    ra_ep = TGT_RA_2017_5 + (d_xi_mas / 3600000.0) / math.cos(dec0)
    dec_ep = TGT_DEC_2017_5 + (d_eta_mas / 3600000.0)
    return ra_ep, dec_ep


def parse_header_html(text: str) -> dict[int, dict[str, str]]:
    parts = re.split(r"<div id=(\d+)>", text)
    hdus: dict[int, dict[str, str]] = {}
    for i in range(1, len(parts), 2):
        hdu_num = int(parts[i])
        chunk = parts[i + 1]
        pairs = re.findall(r"<th><b>(.*?)</b></th>\s*<td>(.*?)</td>", chunk, re.S)
        d = {}
        for k, v in pairs:
            ks = htmllib.unescape(k).strip()
            if ks in STRIP_KEYS:
                continue
            d[ks] = htmllib.unescape(v).strip()
        hdus[hdu_num] = d
    return hdus


def _f(d: dict, k: str, default=None):
    v = d.get(k)
    if v is None or v == "":
        return default
    try:
        return float(v)
    except ValueError:
        return default


def approx_chip_xy(hdu: dict, ra_deg: float, dec_deg: float) -> tuple[float, float]:
    """Invert linear tangent-plane CRVAL/CRPIX/CD (good to ~1-2 pix for footprint check)."""
    crval1 = _f(hdu, "CRVAL1")
    crval2 = _f(hdu, "CRVAL2")
    crpix1 = _f(hdu, "CRPIX1")
    crpix2 = _f(hdu, "CRPIX2")
    cd11 = _f(hdu, "CD1_1")
    cd12 = _f(hdu, "CD1_2")
    cd21 = _f(hdu, "CD2_1")
    cd22 = _f(hdu, "CD2_2")
    if None in (crval1, crval2, crpix1, crpix2, cd11, cd12, cd21, cd22):
        return (float("nan"), float("nan"))
    # Gnomonic tangent-plane projection around (crval1, crval2)
    a0, d0 = math.radians(crval1), math.radians(crval2)
    a, d = math.radians(ra_deg), math.radians(dec_deg)
    cos_c = math.sin(d0) * math.sin(d) + math.cos(d0) * math.cos(d) * math.cos(a - a0)
    xi = math.degrees(math.cos(d) * math.sin(a - a0) / cos_c)
    eta = math.degrees((math.cos(d0) * math.sin(d) - math.sin(d0) * math.cos(d) * math.cos(a - a0)) / cos_c)
    M = np.array([[cd11, cd12], [cd21, cd22]], dtype=float)
    dx, dy = np.linalg.solve(M, np.array([xi, eta]))
    return float(crpix1 + dx), float(crpix2 + dy)


def main():
    near_rows = json.loads((RAW_META / "01c_noirlab_all_instcal_near.json").read_text())
    # All 78 rows on 2015-03-08 + 1 sample row on 2015-03-07
    rows_08 = [r for r in near_rows if r.get("caldat") == "2015-03-08"]
    rows_07 = [r for r in near_rows if r.get("caldat") == "2015-03-07"][:1]
    targets = sorted(rows_07 + rows_08, key=lambda x: (x["caldat"], x["ifilter"], x["dateobs_min"]))
    print(f"Fetching header-only metadata for {len(targets)} instcal files (0 pixels)...")

    parsed_all = {}
    audit_rows = []
    band_mags = {"JX": TGT_J, "HX": TGT_H, "KXs": TGT_K}

    for idx, r in enumerate(targets, 1):
        md5 = r["md5sum"]
        fname = Path(r["archive_filename"]).name
        hdr_url = f"https://astroarchive.noirlab.edu/api/header/{md5}/"
        st, content, sha = net_guard.request_bytes(hdr_url, method="GET", note=f"hdr_{fname}")
        hdus = parse_header_html(content.decode("utf-8", errors="replace"))
        parsed_all[fname] = {"md5sum": md5, "url": r["url"], "hdr_url": hdr_url, "hdr_sha256": sha, "hdus": hdus}

        h0 = hdus.get(0, {})
        mjd_obs = _f(h0, "MJD-OBS", 57090.15)
        ra_ep, dec_ep = propagate_target_icrs(mjd_obs)

        best_chip = None
        best_margin = -1e9
        best_xy = (float("nan"), float("nan"))
        chip_details = {}
        for cnum in (1, 2, 3, 4):
            hc = hdus.get(cnum, {})
            if not hc:
                continue
            nx = int(_f(hc, "NAXIS1", 2046))
            ny = int(_f(hc, "NAXIS2", 2046))
            x, y = approx_chip_xy(hc, ra_ep, dec_ep)
            # Margin inside [1, nx] x [1, ny] in pixels
            margin_pix = min(x - 1.0, nx - x, y - 1.0, ny - y)
            chip_details[f"im{cnum}"] = {
                "x": round(x, 2),
                "y": round(y, 2),
                "margin_pix": round(margin_pix, 2),
                "seeing": _f(hc, f"SEEING{cnum}"),
                "magzero": _f(hc, f"MAGZERO{cnum}"),
                "skymode": _f(hc, "SKYMODE"),
                "rawbcklv": _f(hc, "RAWBCKLV"),
                "detector": hc.get("DETECTOR"),
            }
            if margin_pix > best_margin:
                best_margin = margin_pix
                best_chip = f"im{cnum}"
                best_xy = (x, y)

        band = h0.get("FILTER", r.get("ifilter"))
        exptime = _f(h0, "EXPTIME", r.get("exposure"))
        ncoadd = _f(h0, "NCOADD", 1.0)
        fsample = _f(h0, "FSAMPLE")
        saturate = _f(h0, "SATURATE")
        gain = _f(h0, "GAIN")
        seeing = _f(h0, "SEEING", r.get("seeing"))
        magzero = _f(h0, "MAGZERO")
        skybg = _f(h0, "SKYBG")
        zd = _f(h0, "ZD")
        airmass = _f(h0, "AIRMASS")
        # Chip-specific values if on-chip
        c_info = chip_details.get(best_chip, {}) if best_chip else {}
        c_seeing = c_info.get("seeing") or seeing
        c_mz = c_info.get("magzero") or magzero
        c_sky = c_info.get("skymode") or skybg or 0.0

        # Estimate target peak rate (counts/s) assuming Moffat beta=3 peak fraction ~ 0.14 * (2.5/fwhm_pix)^2
        est_peak_cps = float("nan")
        est_peak_raw_adu = float("nan")
        if c_mz is not None and c_seeing is not None and band in band_mags:
            f_tot_cps = 10.0 ** ((c_mz - band_mags[band]) / 2.5)
            fwhm_pix = c_seeing / 0.40
            # Moffat (beta=3.0): alpha = fwhm / (2*sqrt(2^(1/3)-1)), peak = (beta-1)/(pi*alpha^2)
            alpha = fwhm_pix / (2.0 * math.sqrt(2.0 ** (1.0 / 3.0) - 1.0))
            peak_frac = 2.0 / (math.pi * alpha * alpha)
            est_peak_cps = f_tot_cps * peak_frac + c_sky
            est_peak_raw_adu = est_peak_cps * (exptime or 10.0)

        on_chip = best_margin > 0.0
        row_out = {
            "archive_name": fname,
            "md5sum": md5,
            "url": r["url"],
            "filesize": r.get("filesize"),
            "caldat": r.get("caldat"),
            "dateobs": h0.get("DATE-OBS", r.get("dateobs_min")),
            "mjd_obs": mjd_obs,
            "filter": band,
            "object": h0.get("OBJECT"),
            "seqid": h0.get("SEQID"),
            "exptime": exptime,
            "ncoadd": ncoadd,
            "fsample": fsample,
            "gain": gain,
            "saturate_hdr": saturate,
            "airmass": airmass,
            "zd_deg": zd,
            "seeing_hdr": seeing,
            "seeing_chip": c_seeing,
            "magzero_hdr": magzero,
            "magzero_chip": c_mz,
            "skybg_chip_cps": c_sky,
            "rawbcklv_chip": c_info.get("rawbcklv"),
            "wcsxrms_as": _f(h0, "WCSXRMS"),
            "wcsyrms_as": _f(h0, "WCSYRMS"),
            "best_chip": best_chip,
            "detector": c_info.get("detector"),
            "x_approx": round(best_xy[0], 2),
            "y_approx": round(best_xy[1], 2),
            "margin_pix": round(best_margin, 2),
            "margin_arcsec": round(best_margin * 0.4, 2),
            "on_chip": on_chip,
            "est_peak_cps": round(est_peak_cps, 1) if math.isfinite(est_peak_cps) else None,
            "est_peak_raw_adu": round(est_peak_raw_adu, 1) if math.isfinite(est_peak_raw_adu) else None,
            "est_sat_ratio": round(est_peak_cps / saturate, 2) if (saturate and math.isfinite(est_peak_cps)) else None,
        }
        audit_rows.append(row_out)
        if idx % 15 == 0 or idx == len(targets):
            print(f"  [{idx}/{len(targets)}] {fname}: {band} {best_chip} margin={best_margin:+.1f} pix ({'ON' if on_chip else 'OFF'}), see={c_seeing}, est_peak={est_peak_cps:.0f}/{saturate} cps")

    df = pd.DataFrame(audit_rows)
    df.to_csv(RAW_META / "02_header_footprint_audit.csv", index=False)
    (RAW_META / "02_parsed_headers_sanitized.json").write_text(json.dumps(parsed_all, indent=2) + "\n")

    print("\n=== SUMMARY BY (caldat, filter, seqid, on_chip, best_chip) ===")
    grp = df.groupby(["caldat", "filter", "seqid", "on_chip", "best_chip"], dropna=False).agg(
        n=("archive_name", "count"),
        margin_min_pix=("margin_pix", "min"),
        margin_max_pix=("margin_pix", "max"),
        see_med=("seeing_chip", "median"),
        mz_med=("magzero_chip", "median"),
        sat_hdr=("saturate_hdr", "median"),
        est_peak_med=("est_peak_cps", "median"),
        est_sat_ratio=("est_sat_ratio", "median"),
    )
    print(grp.to_string())

    print("\n=== ON-CHIP EXPOSURES PER BAND ===")
    on = df[df["on_chip"]]
    for b, sub in on.groupby("filter"):
        print(
            f"  {b}: n_on_chip={len(sub)}, chips={dict(sub['best_chip'].value_counts())}, "
            f"margin_pix=[{sub['margin_pix'].min():.1f}, {sub['margin_pix'].max():.1f}], "
            f"seeing=[{sub['seeing_chip'].min():.2f}, {sub['seeing_chip'].max():.2f}]\", "
            f"airmass=[{sub['airmass'].min():.3f}, {sub['airmass'].max():.3f}], "
            f"est_peak_cps=[{sub['est_peak_cps'].min():.0f}, {sub['est_peak_cps'].max():.0f}] vs SAT={sub['saturate_hdr'].median():.0f}"
        )


if __name__ == "__main__":
    main()
