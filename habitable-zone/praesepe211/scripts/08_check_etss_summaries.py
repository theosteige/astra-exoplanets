"""Check exact target presence in NASA Exoplanet Archive ETSS summary tables for:
1. HATNet ETSS (2,656 stars from Hartman+10/11 across 72 fields)
2. KELT Praesepe (KELTP, 66,637 stars from Pepper+08)

Strictly METADATA ONLY:
- Inspects catalog index / summary tables in memory to test coordinate containment within 60 arcsec.
- Records ONLY ID, coordinates, N_points, date range, and survey documentation limits (NO fluxes, NO magnitudes per star, NO light curves).
"""

import math
import os
import re
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA = 130.146463
DEC = 18.796941
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "08_etss_exact_presence.json")


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = max(-1.0, min(1.0, math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)))
    return math.degrees(math.acos(c)) * 3600.0


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_j2000": {"ra_deg": RA, "dec_deg": DEC},
        "hatnet_etss_summary": {},
        "keltp_etss_summary": {},
    }

    # 1. Extract exact summary table URL from ETSS_HATNet.html
    print("1. Finding & checking HATNet ETSS summary table (2,656 stars)...")
    r_hd = rate_limited_request("GET", "https://exoplanetarchive.ipac.caltech.edu/docs/datasethelp/ETSS_HATNet.html", timeout=20)
    tbl_links = [m for m in re.findall(r'href=["\']([^"\']+)["\']', r_hd.text) if any(k in m.lower() for k in (".tbl", "summary", "hatnet", "data/"))]
    out["hatnet_etss_summary"]["doc_links"] = sorted(set(tbl_links))
    print("   HATNet doc links:", out["hatnet_etss_summary"]["doc_links"])

    for lnk in sorted(set(tbl_links)):
        if lnk.endswith(".tbl") or "summary" in lnk.lower():
            full = lnk if lnk.startswith("http") else "https://exoplanetarchive.ipac.caltech.edu" + (lnk if lnk.startswith("/") else "/docs/datasethelp/" + lnk)
            r_t = rate_limited_request("GET", full, timeout=30)
            out["hatnet_etss_summary"]["summary_url"] = r_t.url
            out["hatnet_etss_summary"]["summary_status"] = r_t.status_code
            out["hatnet_etss_summary"]["summary_bytes"] = len(r_t.content)
            if r_t.status_code == 200:
                lines = r_t.text.splitlines()
                # Parse IPAC table header
                header_cols = []
                data_rows = 0
                hits_60arcsec = []
                nearest = (999999.0, None)
                ra_idx = dec_idx = id_idx = npts_idx = None
                for ln in lines:
                    if ln.startswith("|") and not header_cols:
                        header_cols = [c.strip() for c in ln.strip("|").split("|")]
                        for i, c in enumerate(header_cols):
                            cl = c.lower()
                            if cl in ("ra", "ra_deg", "raj2000"):
                                ra_idx = i
                            elif cl in ("dec", "dec_deg", "dej2000"):
                                dec_idx = i
                            elif "id" in cl or "star" in cl:
                                if id_idx is None:
                                    id_idx = i
                            elif "npts" in cl or "n_obs" in cl or "num" in cl:
                                if npts_idx is None:
                                    npts_idx = i
                    elif ln.startswith("|") or ln.startswith("\\") or not ln.strip():
                        continue
                    else:
                        parts = ln.split()
                        if ra_idx is not None and dec_idx is not None and len(parts) > max(ra_idx, dec_idx):
                            try:
                                rval = float(parts[ra_idx])
                                dval = float(parts[dec_idx])
                                data_rows += 1
                                if abs(rval - RA) < 1.5 and abs(dval - DEC) < 1.5:
                                    sep = ang_sep_arcsec(RA, DEC, rval, dval)
                                    sid = parts[id_idx] if id_idx is not None else "?"
                                    if sep < nearest[0]:
                                        nearest = (round(sep, 2), {"id": sid, "ra": rval, "dec": dval})
                                    if sep <= 60.0:
                                        hits_60arcsec.append({"id": sid, "ra": rval, "dec": dval, "sep_arcsec": round(sep, 2)})
                            except ValueError:
                                pass
                out["hatnet_etss_summary"]["header_cols"] = header_cols
                out["hatnet_etss_summary"]["total_rows_parsed"] = data_rows
                out["hatnet_etss_summary"]["hits_within_60arcsec"] = hits_60arcsec
                out["hatnet_etss_summary"]["nearest_within_1p5deg"] = {"sep_arcsec": nearest[0], "star": nearest[1]} if nearest[1] else None
                print(f"   HATNet summary: {data_rows} rows, hits<=60\": {len(hits_60arcsec)}, nearest={out['hatnet_etss_summary']['nearest_within_1p5deg']}")
            break

    # 2. Check KELT Praesepe documentation & summary table link
    print("2. Finding & checking KELT Praesepe (KELTP) documentation & summary table...")
    r_kp = rate_limited_request("GET", "https://exoplanetarchive.ipac.caltech.edu/cgi-bin/TblView/nph-tblView?app=ETSSView&config=conf/KELTP", timeout=25)
    kp_links = [m for m in re.findall(r'href=["\']([^"\']+)["\']', r_kp.text) if any(k in m.lower() for k in ("kelt", "praesepe", "datasethelp", ".tbl", "summary"))]
    out["keltp_etss_summary"]["tblview_links"] = sorted(set(kp_links))
    # Also try standard ETSS help path /docs/datasethelp/ETSS_KELT_Praesepe.html & /docs/datasethelp/ETSS_KELTP.html
    for cand in (
        "https://exoplanetarchive.ipac.caltech.edu/docs/datasethelp/ETSS_KELT_Praesepe.html",
        "https://exoplanetarchive.ipac.caltech.edu/docs/datasethelp/ETSS_KELTP.html",
        "https://exoplanetarchive.ipac.caltech.edu/docs/datasethelp/ETSS_Cluster.html",
    ):
        rc = rate_limited_request("GET", cand, timeout=20)
        if rc.status_code == 200:
            txt = re.sub(r"<[^>]+>", " ", re.sub(r"<script[^>]*>.*?</script>", " ", rc.text, flags=re.S | re.I))
            txt = re.sub(r"\s+", " ", txt).strip()
            tlinks = [m for m in re.findall(r'href=["\']([^"\']+)["\']', rc.text) if ".tbl" in m.lower() or "summary" in m.lower() or "data/ETSS" in m]
            out["keltp_etss_summary"][os.path.basename(cand)] = {"url": rc.url, "status": 200, "links": sorted(set(tlinks)), "excerpt": txt[1500:5500]}
            print(f"   [FOUND 200] {cand}: links={tlinks}")
            # If KELT Praesepe summary .tbl found, inspect in memory ONLY for coordinates/ID/npts (no mags!)
            if "KELT" in cand:
                for tl in sorted(set(tlinks)):
                    if tl.endswith(".tbl") or tl.endswith(".tbl.gz"):
                        full = tl if tl.startswith("http") else "https://exoplanetarchive.ipac.caltech.edu" + (tl if tl.startswith("/") else "/docs/datasethelp/" + tl)
                        rt = rate_limited_request("GET", full, timeout=45)
                        out["keltp_etss_summary"]["summary_tbl_url"] = rt.url
                        out["keltp_etss_summary"]["summary_tbl_status"] = rt.status_code
                        out["keltp_etss_summary"]["summary_tbl_bytes"] = len(rt.content)
                        if rt.status_code == 200 and not tl.endswith(".gz"):
                            lines = rt.text.splitlines()
                            header_cols = []
                            ra_idx = dec_idx = id_idx = npts_idx = None
                            n_rows = 0
                            hits = []
                            nearest = (999999.0, None)
                            for ln in lines:
                                if ln.startswith("|") and not header_cols:
                                    header_cols = [c.strip() for c in ln.strip("|").split("|")]
                                    for i, c in enumerate(header_cols):
                                        cl = c.lower()
                                        if cl in ("ra", "ra_deg", "raj2000"):
                                            ra_idx = i
                                        elif cl in ("dec", "dec_deg", "dej2000"):
                                            dec_idx = i
                                        elif "id" in cl or "star" in cl:
                                            if id_idx is None:
                                                id_idx = i
                                        elif "npts" in cl or "num" in cl or "obs" in cl:
                                            if npts_idx is None:
                                                npts_idx = i
                                elif ln.startswith("|") or ln.startswith("\\") or not ln.strip():
                                    continue
                                else:
                                    parts = ln.split()
                                    if ra_idx is not None and dec_idx is not None and len(parts) > max(ra_idx, dec_idx):
                                        try:
                                            rval = float(parts[ra_idx])
                                            dval = float(parts[dec_idx])
                                            n_rows += 1
                                            if abs(rval - RA) < 0.25 and abs(dval - DEC) < 0.25:
                                                sep = ang_sep_arcsec(RA, DEC, rval, dval)
                                                sid = parts[id_idx] if id_idx is not None else "?"
                                                npts = parts[npts_idx] if (npts_idx is not None and len(parts) > npts_idx) else None
                                                if sep < nearest[0]:
                                                    nearest = (round(sep, 2), {"id": sid, "ra": rval, "dec": dval, "npts": npts})
                                                if sep <= 60.0:
                                                    hits.append({"id": sid, "ra": rval, "dec": dval, "npts": npts, "sep_arcsec": round(sep, 2)})
                                        except ValueError:
                                            pass
                            out["keltp_etss_summary"]["header_cols"] = header_cols
                            out["keltp_etss_summary"]["total_rows_parsed"] = n_rows
                            out["keltp_etss_summary"]["hits_within_60arcsec"] = hits
                            out["keltp_etss_summary"]["nearest_within_15arcmin"] = {"sep_arcsec": nearest[0], "star": nearest[1]} if nearest[1] else None
                            print(f"   KELTP summary: {n_rows} rows, hits<=60\": {hits}, nearest={out['keltp_etss_summary']['nearest_within_15arcmin']}")
                        break

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
