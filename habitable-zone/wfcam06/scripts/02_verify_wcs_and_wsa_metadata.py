"""Step 2 (HEADER-ONLY / METADATA-ONLY, ZERO PIXELS):
1. Fetch complete ESO ASCII FITS headers (/hdr?DpId=...) for all 20 PRAESEPE:2_3:1_0 frames
   and representative PRAESEPE:2_3:{0_1,0_0,1_1} frames.
2. Evaluate exact 4-detector ZPN WCS footprint (astropy.wcs) at Gaia-DR4-propagated
   target coordinates for each observation MJD.
3. Inspect WSA public SQL interface and query UKIDSSDR11PLUS Multiframe / MultiframeDetector /
   gcsDetection metadata covering EPIC 211904757 (strictly metadata/headers, ZERO pixels).
"""

import csv
import html
import io
import json
import math
import os
import re
import sys
import warnings
from datetime import datetime, timezone

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import guarded_request, save_json, get_cumulative_network_bytes, check_disk_free

warnings.filterwarnings("ignore", category=FITSFixedWarning)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_META = os.path.join(BASE_DIR, "raw_meta")
HDR_DIR = os.path.join(RAW_META, "eso_headers")
os.makedirs(HDR_DIR, exist_ok=True)

# Gaia DR4 (ep = 2017.5 Jyear TCB = MJD 57936.125)
RA_20175 = 130.14671082
DEC_20175 = 18.79649230
PMRA_MAS_YR = 48.278   # mu_alpha*
PMDEC_MAS_YR = -92.232
MJD_20175 = 57936.125


def propagate_target(mjd: float) -> tuple[float, float, float]:
    """Propagate Gaia DR4 ICRS position linearly to epoch MJD."""
    dt_yr = (mjd - MJD_20175) / 365.25
    cosd = math.cos(math.radians(DEC_20175))
    ra = RA_20175 + (PMRA_MAS_YR * dt_yr) / (3600000.0 * cosd)
    dec = DEC_20175 + (PMDEC_MAS_YR * dt_yr) / 3600000.0
    jyear = 2017.5 + dt_yr
    return ra, dec, jyear


def parse_eso_hdr_html(text: str) -> list[fits.Header]:
    """Parse ESO /hdr HTML response into a list of astropy FITS Headers (Primary + 4 extensions)."""
    m = re.search(r"<pre>(.*?)</pre>", text, flags=re.S | re.I)
    if not m:
        raise ValueError("No <pre> block in ESO /hdr response")
    raw = html.unescape(m.group(1))
    headers = []
    cur_lines = []
    for line in raw.splitlines():
        if line.strip() == "END":
            hdr = fits.Header()
            for card_str in cur_lines:
                # Pad or trim to 80 chars for clean FITS card parsing
                s80 = card_str[:80].ljust(80)
                try:
                    card = fits.Card.fromstring(s80)
                    hdr.append(card, bottom=True)
                except Exception:
                    pass
            headers.append(hdr)
            cur_lines = []
        else:
            if line.strip():
                cur_lines.append(line)
    return headers


def eval_4det_footprint(headers: list[fits.Header], ra_tgt: float, dec_tgt: float) -> dict:
    """Evaluate exact ZPN WCS target pixel coordinates on all 4 WFCAM camera extensions."""
    pri = headers[0]
    cams = {}
    hit_cam = None
    for ext_idx, hdr in enumerate(headers[1:], start=1):
        camnum = int(hdr.get("CAMNUM", ext_idx))
        nx = int(hdr.get("ZNAXIS1", hdr.get("NAXIS1", 2048)))
        ny = int(hdr.get("ZNAXIS2", hdr.get("NAXIS2", 2048)))
        # Build a clean 2D image header for astropy.wcs (strip BINTABLE cards)
        wh = fits.Header()
        wh["NAXIS"] = 2
        wh["NAXIS1"] = nx
        wh["NAXIS2"] = ny
        for key in (
            "CTYPE1", "CTYPE2", "CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2",
            "CRUNIT1", "CRUNIT2", "CD1_1", "CD1_2", "CD2_1", "CD2_2",
            "PV2_1", "PV2_2", "PV2_3", "PV2_4", "PV2_5", "RADESYS", "EQUINOX",
        ):
            if key in hdr:
                wh[key] = hdr[key]
            elif key in pri and key in ("RADESYS", "EQUINOX"):
                wh[key] = pri[key]
        w = WCS(wh)
        x_pix, y_pix = w.all_world2pix(ra_tgt, dec_tgt, 1)  # 1-indexed FITS convention
        x_pix = float(x_pix)
        y_pix = float(y_pix)
        # Distance inside chip (positive = inside, negative = outside)
        margin_x = min(x_pix - 1.0, nx - x_pix)
        margin_y = min(y_pix - 1.0, ny - y_pix)
        edge_margin_pix = min(margin_x, margin_y)
        inside = (1.0 <= x_pix <= nx) and (1.0 <= y_pix <= ny)
        # Corners in sky coordinates
        corners_pix = np.array([[1, 1], [nx, 1], [nx, ny], [1, ny]], dtype=float)
        c_ra, c_dec = w.all_pix2world(corners_pix[:, 0], corners_pix[:, 1], 1)
        # Local pixel scale via small Jacobian step
        ra0, dec0 = w.all_pix2world(x_pix, y_pix, 1)
        rax, decx = w.all_pix2world(x_pix + 1.0, y_pix, 1)
        ray, decy = w.all_pix2world(x_pix, y_pix + 1.0, 1)
        cosd = math.cos(math.radians(float(dec0)))
        sx = math.hypot((float(rax) - float(ra0)) * cosd, float(decx) - float(dec0)) * 3600.0
        sy = math.hypot((float(ray) - float(ra0)) * cosd, float(decy) - float(dec0)) * 3600.0
        cams[f"cam{camnum}"] = {
            "ext_idx": ext_idx,
            "camnum": camnum,
            "detectid": str(hdr.get("DETECTID", "")).strip(),
            "nx": nx,
            "ny": ny,
            "x_pix_1idx": round(x_pix, 3),
            "y_pix_1idx": round(y_pix, 3),
            "inside": bool(inside),
            "edge_margin_pix": round(edge_margin_pix, 2),
            "edge_margin_arcsec": round(edge_margin_pix * 0.5 * (sx + sy), 2),
            "local_scale_as_pix": [round(sx, 5), round(sy, 5)],
            "ra_range": [round(float(np.min(c_ra)), 6), round(float(np.max(c_ra)), 6)],
            "dec_range": [round(float(np.min(c_dec)), 6), round(float(np.max(c_dec)), 6)],
        }
        if inside:
            hit_cam = camnum
    return {
        "object": str(pri.get("OBJECT", "")).strip(),
        "project": str(pri.get("PROJECT", "")).strip(),
        "filter": str(pri.get("FILTER", "")).strip(),
        "date_obs": str(pri.get("DATE-OBS", "")).strip(),
        "mjd_obs": float(pri.get("MJD-OBS", 0.0)),
        "exptime": float(pri.get("EXPTIME", 0.0)),
        "njitter": int(pri.get("NJITTER", 0)),
        "jitter_i": int(pri.get("JITTER_I", 0)),
        "jitter_x": float(pri.get("JITTER_X", 0.0)),
        "jitter_y": float(pri.get("JITTER_Y", 0.0)),
        "nustep": int(pri.get("NUSTEP", 0)),
        "ustep_i": int(pri.get("USTEP_I", 0)),
        "ustep_x": float(pri.get("USTEP_X", 0.0)),
        "ustep_y": float(pri.get("USTEP_Y", 0.0)),
        "amstart": float(pri.get("AMSTART", 0.0)),
        "csotau": float(pri.get("CSOTAU", 0.0)) if str(pri.get("CSOTAU", "")).strip() not in ("", "None") else None,
        "obsnum": int(pri.get("OBSNUM", 0)),
        "grpnum": int(pri.get("GRPNUM", 0)),
        "origfile": str(pri.get("ORIGFILE", "")).strip(),
        "ra_tel": float(pri.get("RA", 0.0)),
        "dec_tel": float(pri.get("DEC", 0.0)),
        "hit_cam": hit_cam,
        "cams": cams,
    }


def fetch_eso_header(dp_id: str) -> list[fits.Header]:
    cache_path = os.path.join(HDR_DIR, f"{dp_id}.html")
    if os.path.exists(cache_path):
        with open(cache_path, "r", encoding="utf-8") as f:
            txt = f.read()
    else:
        r = guarded_request(
            "GET",
            f"https://archive.eso.org/hdr?DpId={dp_id}",
            mode="HEADER_ONLY_METADATA",
            note=f"ESO FITS ASCII header only for {dp_id}",
            timeout=30,
        )
        r.raise_for_status()
        txt = r.text
        with open(cache_path, "w", encoding="utf-8") as f:
            f.write(txt)
    return parse_eso_hdr_html(txt)


def probe_wsa_metadata(ra_2006: float, dec_2006: float) -> dict:
    """Inspect WSA SQL_form.jsp and submit a metadata-only SQL query to public UKIDSSDR11PLUS."""
    out = {}
    r_form = guarded_request(
        "GET",
        "http://wsa.roe.ac.uk:8080/wsa/SQL_form.jsp",
        mode="HEADER_ONLY_METADATA",
        note="Inspect WSA SQL_form.jsp public databases and form action",
        timeout=30,
    )
    html_form = r_form.text
    with open(os.path.join(RAW_META, "wsa_sql_form.html"), "w", encoding="utf-8") as f:
        f.write(html_form)

    # Extract database options and form action
    dbs = re.findall(r'<option[^>]*value=["\']([^"\']+)["\'][^>]*>([^<]*)', html_form, flags=re.I)
    action_m = re.search(r'<form[^>]*action=["\']([^"\']+)["\']', html_form, flags=re.I)
    out["form_action"] = action_m.group(1) if action_m else None
    out["db_options"] = dbs[:30]
    print(f"WSA SQL form action={out['form_action']}, n_options={len(dbs)}", flush=True)
    for val, lbl in dbs[:15]:
        print(f"   WSA option: {val} -> {lbl.strip()}", flush=True)

    # Submit a metadata-only SQL query to UKIDSSDR11PLUS for MultiframeDetector frames covering target!
    # Look for exact action URL
    sql_url = "http://wsa.roe.ac.uk:8080/wsa/WSASQL"
    if out["form_action"]:
        act = out["form_action"]
        if act.startswith("http"):
            sql_url = act
        elif act.startswith("/"):
            sql_url = "http://wsa.roe.ac.uk:8080" + act
        else:
            sql_url = "http://wsa.roe.ac.uk:8080/wsa/" + act

    # Query 1: Multiframe + MultiframeDetector covering (ra_2006, dec_2006)
    sql_mf = (
        "SELECT TOP 200 m.multiframeID, m.fileName, m.frameType, m.filterID, f.shortName AS filt, "
        "m.utDate, m.mjdObs, m.expTime, m.nuStep, m.njitter, m.object, m.project, m.obsNum, "
        "m.raBase, m.decBase, m.deprecated, "
        "d.extNum, d.detNum, d.seeing, d.avStellarEll, d.skyLevel, d.skyNoise, d.photZPCat, "
        "d.raMin, d.raMax, d.decMin, d.decMax, d.xPixSize, d.yPixSize, d.deprecated AS detDep "
        "FROM Multiframe AS m "
        "JOIN MultiframeDetector AS d ON m.multiframeID = d.multiframeID "
        "JOIN Filter AS f ON m.filterID = f.filterID "
        f"WHERE {ra_2006:.6f} BETWEEN d.raMin AND d.raMax "
        f"AND {dec_2006:.6f} BETWEEN d.decMin AND d.decMax "
        "ORDER BY m.mjdObs, m.frameType"
    )

    for db_name in ("UKIDSSDR11PLUS", "UKIDSSDR10PLUS"):
        try:
            r_sql = guarded_request(
                "POST",
                sql_url,
                mode="HEADER_ONLY_METADATA",
                note=f"WSA SQL metadata-only MultiframeDetector query ({db_name})",
                data={
                    "database": db_name,
                    "programmeID": "all",
                    "from": "sql",
                    "formaction": "freeform",
                    "sqlstmt": sql_mf,
                    "rows": "500",
                    "timeout": "60",
                    "format": "CSV",
                    "compress": "NONE",
                    "emailAddress": "",
                },
                timeout=60,
            )
            txt = r_sql.text
            out[f"sql_{db_name}_status"] = r_sql.status_code
            out[f"sql_{db_name}_bytes"] = len(r_sql.content)
            out[f"sql_{db_name}_preview"] = txt[:1500]
            with open(os.path.join(RAW_META, f"wsa_multiframe_{db_name}.txt"), "w", encoding="utf-8") as f:
                f.write(txt)
            # Check if response links to a downloadable CSV result file
            csv_links = re.findall(r'href=["\']([^"\']*\.csv[^"\']*)["\']', txt, flags=re.I)
            out[f"sql_{db_name}_csv_links"] = csv_links
            print(f"WSA {db_name} SQL status={r_sql.status_code}, bytes={len(r_sql.content)}, csv_links={csv_links}", flush=True)
            if csv_links:
                c_url = csv_links[0]
                if not c_url.startswith("http"):
                    c_url = "http://wsa.roe.ac.uk:8080" + (c_url if c_url.startswith("/") else "/wsa/" + c_url)
                r_csv = guarded_request(
                    "GET",
                    c_url,
                    mode="HEADER_ONLY_METADATA",
                    note=f"Download WSA SQL metadata CSV ({db_name})",
                    timeout=30,
                )
                csv_path = os.path.join(RAW_META, f"wsa_multiframe_{db_name}.csv")
                with open(csv_path, "w", encoding="utf-8") as f:
                    f.write(r_csv.text)
                n_rows = max(0, len([ln for ln in r_csv.text.splitlines() if ln.strip() and not ln.startswith("#")]) - 1)
                out[f"sql_{db_name}_csv_rows"] = n_rows
                print(f"   Downloaded WSA metadata CSV: {n_rows} rows -> {csv_path}", flush=True)
                break
        except Exception as e:
            out[f"sql_{db_name}_error"] = str(e)
            print(f"WSA {db_name} SQL error: {e}", flush=True)

    return out


def main():
    print("=== STEP 2: EXACT HEADER-ONLY 4-DETECTOR ZPN WCS & WSA METADATA ===", flush=True)
    check_disk_free()

    wide_csv = os.path.join(RAW_META, "eso_wfcam_wide_0p75deg.csv")
    with open(wide_csv, "r", encoding="utf-8") as f:
        wide_rows = list(csv.DictReader(f))

    # Select ALL PRAESEPE:2_3:1_0 rows + 1 representative frame each of 0_1, 0_0, 1_1 (2006-11-19)
    # Plus check 1 frame of 2_3:0_1 on 2006-11-20 and 2009-05-03
    target_tile_rows = [r for r in wide_rows if r["object"].upper() == "PRAESEPE:2_3:1_0"]
    gap_check_rows = []
    for obj in ("PRAESEPE:2_3:0_1", "PRAESEPE:2_3:0_0", "PRAESEPE:2_3:1_1"):
        for dt in ("2006-11-19", "2006-11-20", "2009-05-03"):
            matches = [r for r in wide_rows if r["object"].upper() == obj and r["date_obs"].startswith(dt)]
            if matches:
                gap_check_rows.append(matches[0])

    print(f"Fetching ESO ASCII headers (ZERO pixels): {len(target_tile_rows)} PRAESEPE:2_3:1_0 + {len(gap_check_rows)} gap-check pawprints", flush=True)

    results_1_0 = []
    for r in target_tile_rows:
        dp_id = r["dp_id"]
        hdrs = fetch_eso_header(dp_id)
        mjd = float(hdrs[0].get("MJD-OBS", r["mjd_obs"]))
        ra_ep, dec_ep, jyr = propagate_target(mjd)
        fp = eval_4det_footprint(hdrs, ra_ep, dec_ep)
        fp["dp_id"] = dp_id
        fp["target_epoch_jyr"] = round(jyr, 5)
        fp["target_ra_ep"] = round(ra_ep, 7)
        fp["target_dec_ep"] = round(dec_ep, 7)
        results_1_0.append(fp)
        hc = fp["hit_cam"]
        if hc:
            c = fp["cams"][f"cam{hc}"]
            print(
                f"  HIT  | {dp_id} | {fp['filter']:<2s} | exp={fp['exptime']:4.1f}s | jit={fp['jitter_i']}/{fp['njitter']} "
                f"ustep={fp['ustep_i']}/{fp['nustep']} | AM={fp['amstart']:.3f} | CAM{hc} ({c['detectid']}) "
                f"xy=({c['x_pix_1idx']:.2f}, {c['y_pix_1idx']:.2f}) margin={c['edge_margin_arcsec']:.1f}\"",
                flush=True,
            )
        else:
            print(f"  MISS | {dp_id} | {fp['filter']:<2s} | exp={fp['exptime']:4.1f}s", flush=True)

    results_gap = []
    print("\nGap verification on PRAESEPE:2_3:{0_1, 0_0, 1_1}:", flush=True)
    for r in gap_check_rows:
        dp_id = r["dp_id"]
        hdrs = fetch_eso_header(dp_id)
        mjd = float(hdrs[0].get("MJD-OBS", r["mjd_obs"]))
        ra_ep, dec_ep, jyr = propagate_target(mjd)
        fp = eval_4det_footprint(hdrs, ra_ep, dec_ep)
        fp["dp_id"] = dp_id
        fp["target_epoch_jyr"] = round(jyr, 5)
        fp["target_ra_ep"] = round(ra_ep, 7)
        fp["target_dec_ep"] = round(dec_ep, 7)
        results_gap.append(fp)
        # Find nearest detector edge across all 4 cams
        best_margin = max(c["edge_margin_arcsec"] for c in fp["cams"].values())
        best_cam = max(fp["cams"].values(), key=lambda c: c["edge_margin_arcsec"])
        print(
            f"  {'HIT ' if fp['hit_cam'] else 'GAP '} | {fp['object']:<16s} | {fp['date_obs'][:10]} | {fp['filter']:<2s} | "
            f"nearest=CAM{best_cam['camnum']} margin={best_margin:+.1f}\" (xy={best_cam['x_pix_1idx']:.1f}, {best_cam['y_pix_1idx']:.1f})",
            flush=True,
        )

    # Probe WSA public metadata
    ra_2006, dec_2006, _ = propagate_target(54058.634)
    print("\nProbing WSA public UKIDSS metadata (ZERO pixels)...", flush=True)
    wsa_out = probe_wsa_metadata(ra_2006, dec_2006)

    out = {
        "mode": "HEADER_ONLY_METADATA",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "praesepe_2_3_1_0_frames": results_1_0,
        "praesepe_2_3_gap_checks": results_gap,
        "wsa_metadata_probe": wsa_out,
        "cumulative_network_bytes": get_cumulative_network_bytes(),
    }
    out_path = os.path.join(RAW_META, "02_wcs_footprint_and_wsa_meta.json")
    sha = save_json(out_path, out)
    print(f"\nSaved {out_path} (sha256={sha}, cum_net={out['cumulative_network_bytes']} B)", flush=True)


if __name__ == "__main__":
    main()
