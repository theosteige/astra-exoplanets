"""Check KELT Praesepe (Pepper+08) ETSS summary table at NASA Exoplanet Archive (metadata only).

Checks Content-Length via HEAD first, then parses ONLY star_id, ra, dec, npts, start/end dates
in memory (strictly NO magnitudes/fluxes stored, NO light-curve files downloaded).
"""

import math
import os
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA = 130.146463
DEC = 18.796941
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "09_keltp_exact_presence.json")


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = max(-1.0, min(1.0, math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)))
    return math.degrees(math.acos(c)) * 3600.0


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_j2000": {"ra_deg": RA, "dec_deg": DEC},
        "candidates": {},
    }
    candidates = [
        "https://exoplanetarchive.ipac.caltech.edu/data/ETSS/KELT/dataset/KELT_Praesepe.tbl",
        "https://exoplanetarchive.ipac.caltech.edu/data/ETSS/KELT/dataset/KELTP.tbl",
        "https://exoplanetarchive.ipac.caltech.edu/docs/datasethelp/ETSS_KELT_Praesepe.html",
        "https://exoplanetarchive.ipac.caltech.edu/data/ETSS/KELT/dataset/KELT.tbl",
    ]
    found_url = None
    for url in candidates:
        r = rate_limited_request("HEAD", url, timeout=15)
        cl = r.headers.get("Content-Length")
        out["candidates"][url] = {"status": r.status_code, "content_length": cl}
        print(f"HEAD {url} -> {r.status_code} (len={cl})")
        if r.status_code == 200 and url.endswith(".tbl"):
            if cl is None or int(cl) < 40 * 1024 * 1024:
                found_url = url
                break

    if found_url:
        print(f"Streaming/checking {found_url} in memory (coords/ID/npts ONLY, no photometry saved)...")
        r = rate_limited_request("GET", found_url, timeout=60)
        lines = r.text.splitlines()
        header_cols = []
        ra_idx = dec_idx = id_idx = npts_idx = start_idx = end_idx = None
        n_rows = 0
        hits_60 = []
        nearest = (999999.0, None)
        ra_min, ra_max, dec_min, dec_max = 999.0, -999.0, 999.0, -999.0
        for ln in lines:
            if ln.startswith("|") and not header_cols:
                header_cols = [c.strip() for c in ln.strip("|").split("|")]
                for i, c in enumerate(header_cols):
                    cl = c.lower()
                    if cl in ("ra", "ra_deg", "raj2000"):
                        ra_idx = i
                    elif cl in ("dec", "dec_deg", "dej2000"):
                        dec_idx = i
                    elif "star_id" in cl or "starid" in cl or cl == "id":
                        if id_idx is None:
                            id_idx = i
                    elif "npts" in cl or "num" in cl:
                        if npts_idx is None:
                            npts_idx = i
                    elif "start" in cl:
                        if start_idx is None:
                            start_idx = i
                    elif "end" in cl or "stop" in cl:
                        if end_idx is None:
                            end_idx = i
            elif ln.startswith("|") or ln.startswith("\\") or not ln.strip():
                continue
            else:
                parts = ln.split()
                if ra_idx is not None and dec_idx is not None and len(parts) > max(ra_idx, dec_idx):
                    try:
                        rval = float(parts[ra_idx])
                        dval = float(parts[dec_idx])
                        n_rows += 1
                        if rval < ra_min: ra_min = rval
                        if rval > ra_max: ra_max = rval
                        if dval < dec_min: dec_min = dval
                        if dval > dec_max: dec_max = dval
                        if abs(rval - RA) < 0.2 and abs(dval - DEC) < 0.2:
                            sep = ang_sep_arcsec(RA, DEC, rval, dval)
                            rec = {
                                "star_id": parts[id_idx] if id_idx is not None else "?",
                                "ra": rval,
                                "dec": dval,
                                "npts": parts[npts_idx] if (npts_idx is not None and len(parts) > npts_idx) else None,
                                "start": parts[start_idx] if (start_idx is not None and len(parts) > start_idx) else None,
                                "end": parts[end_idx] if (end_idx is not None and len(parts) > end_idx) else None,
                                "sep_arcsec": round(sep, 2),
                            }
                            if sep < nearest[0]:
                                nearest = (round(sep, 2), rec)
                            if sep <= 60.0:
                                hits_60.append(rec)
                    except ValueError:
                        pass
        out["kelt_praesepe_parsed"] = {
            "url": found_url,
            "bytes": len(r.content),
            "header_cols": header_cols,
            "total_rows": n_rows,
            "ra_bounds_deg": [round(ra_min, 4), round(ra_max, 4)],
            "dec_bounds_deg": [round(dec_min, 4), round(dec_max, 4)],
            "hits_within_60arcsec": hits_60,
            "nearest_within_12arcmin": nearest[1],
        }
        print(f"KELT Praesepe: {n_rows} stars, RA=[{ra_min:.2f}, {ra_max:.2f}], Dec=[{dec_min:.2f}, {dec_max:.2f}]")
        print(f"   hits <= 60\": {hits_60}")
        print(f"   nearest: {nearest[1]}")

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
