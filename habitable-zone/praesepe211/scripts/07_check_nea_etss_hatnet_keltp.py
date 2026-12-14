"""Check NASA Exoplanet Archive ETSS metadata for HATNet (72 public fields) and KELT Praesepe (KELTP).

Strictly METADATA ONLY:
- Inspects ETSS form endpoints, documentation, and field lists (in-memory tar listing of 66 KB wget index).
- Checks target presence (ID/coords/field/npts/date span ONLY) at (130.146463, +18.796941).
- NEVER downloads any light-curve file or observation-level photometry.
"""

import io
import os
import re
import sys
import tarfile
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA = 130.146463
DEC = 18.796941
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "07_nea_etss_hatnet_keltp.json")


def strip_html(html: str) -> str:
    t = re.sub(r"<script[^>]*>.*?</script>", " ", html, flags=re.S | re.I)
    t = re.sub(r"<style[^>]*>.*?</style>", " ", t, flags=re.S | re.I)
    t = re.sub(r"<[^>]+>", " ", t)
    return re.sub(r"\s+", " ", t).strip()


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_j2000": {"ra_deg": RA, "dec_deg": DEC},
        "hatnet_etss": {},
        "keltp_etss": {},
        "bulk_index_links": {},
    }

    # 1. Get exact hrefs for HATNet_download.tar.gz & KELTP_download.tar.gz from bulk_data_download
    print("1. Inspecting NEA bulk_data_download links for HATNet & KELT Praesepe...")
    r_bd = rate_limited_request("GET", "https://exoplanetarchive.ipac.caltech.edu/bulk_data_download/", timeout=20)
    etss_links = [m for m in re.findall(r'href=["\']([^"\']+)["\']', r_bd.text) if any(k in m for k in ("HATNet", "KELTP", "cluster_download", "TrES", "XO_download"))]
    out["bulk_index_links"]["etss_tarballs"] = sorted(set(etss_links))
    print("   ETSS tarball links:", out["bulk_index_links"]["etss_tarballs"])

    # 2. Inspect HATNet_download.tar.gz in memory (66 KB wget index ONLY - NO light curves!)
    for lnk in etss_links:
        if "HATNet_download.tar.gz" in lnk:
            full = lnk if lnk.startswith("http") else "https://exoplanetarchive.ipac.caltech.edu" + (lnk if lnk.startswith("/") else "/bulk_data_download/" + lnk)
            r_tar = rate_limited_request("GET", full, timeout=25)
            out["hatnet_etss"]["tar_status"] = r_tar.status_code
            out["hatnet_etss"]["tar_bytes"] = len(r_tar.content)
            if r_tar.status_code == 200:
                tf = tarfile.open(fileobj=io.BytesIO(r_tar.content), mode="r:gz")
                names = tf.getnames()
                # Extract field numbers from member filenames and inside small wget files
                field_nums = set()
                sample_lines = []
                for m in tf.getmembers():
                    if m.isfile():
                        field_nums.update(re.findall(r"G(\d{3})", m.name))
                        field_nums.update(re.findall(r"hatnet[_-]?(\d{3})", m.name, flags=re.I))
                        data = tf.extractfile(m).read().decode("utf-8", errors="ignore")
                        field_nums.update(re.findall(r"HAT-(\d{3})-", data))
                        field_nums.update(re.findall(r"field[_=]?(\d{3})", data, flags=re.I))
                        if len(sample_lines) < 5:
                            sample_lines.extend(data.splitlines()[:3])
                out["hatnet_etss"]["tar_member_count"] = len(names)
                out["hatnet_etss"]["tar_members_sample"] = names[:40]
                out["hatnet_etss"]["fields_found_sorted"] = sorted(field_nums)
                out["hatnet_etss"]["sample_wget_lines"] = sample_lines[:5]
                print(f"   HATNet tar: {len(names)} members, {len(field_nums)} fields -> {sorted(field_nums)[:25]} ...")
                print("   Field 268 (Praesepe) in HATNet ETSS? ->", "268" in field_nums)
                print("   Field 267/268/269/315/316 in HATNet ETSS? ->", [f for f in ("267", "268", "269", "314", "315", "316", "221", "222") if f in field_nums])

    # 3. Query NEA ETSS HATNet cone search CGI (from HATNet_index.html form) for target (130.146463, +18.796941)
    print("2. Inspecting HATNet_index.html form action & testing metadata cone search...")
    r_hi = rate_limited_request("GET", "https://exoplanetarchive.ipac.caltech.edu/applications/ETSS/HATNet_index.html", timeout=20)
    form_actions = re.findall(r'<form[^>]+action=["\']([^"\']+)["\']', r_hi.text, flags=re.I)
    out["hatnet_etss"]["form_actions"] = form_actions
    print("   HATNet form actions:", form_actions)

    # Check NEA API (nph-nstedAPI) metadata tables for hatnet & keltp (ONLY starid/ra/dec/npts/start/stop — NO mags!)
    for tbl, cols in (
        ("hatnet", "starid,ra,dec,npts,start_date,end_date,filter,phot_method"),
        ("keltp", "starid,ra,dec,npts,start_date,end_date"),
        ("kelt_praesepe", "starid,ra,dec,npts"),
    ):
        try:
            r_api = rate_limited_request(
                "GET",
                "https://exoplanetarchive.ipac.caltech.edu/cgi-bin/nstedAPI/nph-nstedAPI",
                params={
                    "table": tbl,
                    "select": "count(*)",
                    "where": f"ra between {RA-0.5} and {RA+0.5} and dec between {DEC-0.5} and {DEC+0.5}",
                    "format": "csv",
                },
                timeout=25,
            )
            out["hatnet_etss"][f"nstedAPI_{tbl}_0p5deg"] = {"status": r_api.status_code, "text": r_api.text[:600]}
            print(f"   nstedAPI {tbl} (0.5deg): status={r_api.status_code} -> {r_api.text.strip()[:200]}")
        except Exception as e:
            out["hatnet_etss"][f"nstedAPI_{tbl}_0p5deg"] = {"error": str(e)}

    # 4. Inspect KELT Praesepe (KELTP) ETSS documentation & metadata table
    print("3. Checking KELT Praesepe (KELTP) ETSS holdings page & metadata...")
    try:
        r_kp_doc = rate_limited_request("GET", "https://exoplanetarchive.ipac.caltech.edu/docs/datasethelp/ETSS_KELT.html", timeout=20)
        out["keltp_etss"]["doc_ETSS_KELT"] = {"status": r_kp_doc.status_code, "excerpt": strip_html(r_kp_doc.text)[:3500]}
        print(f"   ETSS_KELT.html: {r_kp_doc.status_code}")
    except Exception as e:
        out["keltp_etss"]["doc_ETSS_KELT"] = {"error": str(e)}

    try:
        r_kp_view = rate_limited_request(
            "GET",
            "https://exoplanetarchive.ipac.caltech.edu/cgi-bin/TblView/nph-tblView?app=ETSSView&config=conf/KELTP",
            timeout=25,
        )
        out["keltp_etss"]["tblview_status"] = r_kp_view.status_code
        out["keltp_etss"]["tblview_excerpt"] = strip_html(r_kp_view.text)[:2000]
        # Look for datasethelp links in tblview
        help_links = sorted(set(re.findall(r'href=["\']([^"\']*datasethelp[^"\']*)["\']', r_kp_view.text, flags=re.I)))
        out["keltp_etss"]["help_links"] = help_links
        print(f"   KELTP tblview: {r_kp_view.status_code}, help_links={help_links}")
    except Exception as e:
        out["keltp_etss"]["tblview_error"] = str(e)

    # Also inspect KELTP_download.tar.gz (392 KB wget script index — NO light curves downloaded!) to see total star count & whether EPIC 211904757 / 08403514 is in it!
    for lnk in etss_links:
        if "KELTP_download.tar.gz" in lnk:
            full = lnk if lnk.startswith("http") else "https://exoplanetarchive.ipac.caltech.edu" + (lnk if lnk.startswith("/") else "/bulk_data_download/" + lnk)
            r_tar = rate_limited_request("GET", full, timeout=30)
            out["keltp_etss"]["tar_status"] = r_tar.status_code
            out["keltp_etss"]["tar_bytes"] = len(r_tar.content)
            if r_tar.status_code == 200:
                tf = tarfile.open(fileobj=io.BytesIO(r_tar.content), mode="r:gz")
                names = tf.getnames()
                total_wget_lines = 0
                matches_target = []
                sample_lines = []
                for m in tf.getmembers():
                    if m.isfile():
                        data = tf.extractfile(m).read().decode("utf-8", errors="ignore")
                        lines = [ln for ln in data.splitlines() if ln.strip() and not ln.strip().startswith("#")]
                        total_wget_lines += len(lines)
                        if len(sample_lines) < 5:
                            sample_lines.extend(lines[:5])
                        for ln in lines:
                            if "084035" in ln or "211904757" in ln:
                                matches_target.append(ln[:200])
                out["keltp_etss"]["tar_members"] = names[:20]
                out["keltp_etss"]["total_lc_urls_in_keltp"] = total_wget_lines
                out["keltp_etss"]["sample_lines"] = sample_lines[:5]
                out["keltp_etss"]["target_string_matches"] = matches_target[:10]
                print(f"   KELTP tar: {len(names)} files, {total_wget_lines} star LC URLs, sample={sample_lines[:2]}")

    # 5. Also check HATNet full text of ETSS_HATNet.html (beyond first 4000 chars) to see field list / mag range!
    try:
        r_hd = rate_limited_request("GET", "https://exoplanetarchive.ipac.caltech.edu/docs/datasethelp/ETSS_HATNet.html", timeout=20)
        txt = strip_html(r_hd.text)
        out["hatnet_etss"]["etss_hatnet_doc_tail"] = txt[3000:]
    except Exception as e:
        out["hatnet_etss"]["etss_hatnet_doc_tail_err"] = str(e)

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
