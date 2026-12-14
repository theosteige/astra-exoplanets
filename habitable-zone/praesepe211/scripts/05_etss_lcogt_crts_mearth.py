"""Final targeted metadata checks:
1. LCOGT Science Archive: complete pagination of public EXPOSE frames covering POINT(130.146463 18.796941)
2. NASA Exoplanet Archive ETSS: HATNet_index.html, bulk_data_download, KELT Praesepe (KELTP), Cluster, TrES, XO metadata
3. CRTS / CSDR3: image coverage metadata only (FAQ + coverage page; NO flux/light curves)
4. MEarth: Harvard Dataverse metadata + lweb.cfa.harvard.edu/MEarth DR target-list check (only this star)
5. VizieR Pan-STARRS DR1 (II/349/ps1): parse non-comment epoch-count row (Ns, Nd, gN..yN only; NO mags)
6. ESO FORS1 & WFCAM exact pointings/dates/exposures (check FOV overlap with target)
7. Check Praesepe ground wide-field surveys via VizieR catalog metadata (e.g. UKIDSS GCS II/319, SDSS, DANCe, etc.)

Strictly METADATA ONLY: no light curves, no flux/mag samples, no pixels/images, no spectra/RVs.
"""

import math
import os
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA = 130.146463
DEC = 18.796941
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "05_etss_lcogt_crts_mearth.json")


def ang_sep_arcmin(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = max(-1.0, min(1.0, math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)))
    return math.degrees(math.acos(c)) * 60.0


def strip_html(html: str) -> str:
    t = re.sub(r"<script[^>]*>.*?</script>", " ", html, flags=re.S | re.I)
    t = re.sub(r"<style[^>]*>.*?</style>", " ", t, flags=re.S | re.I)
    t = re.sub(r"<[^>]+>", " ", t)
    return re.sub(r"\s+", " ", t).strip()


def tap_csv(endpoint: str, adql: str, timeout: int = 45) -> str:
    try:
        resp = rate_limited_request(
            "POST",
            endpoint,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=timeout,
        )
        if resp.status_code != 200:
            return f"HTTP {resp.status_code}: {resp.text[:500]}"
        return resp.text
    except Exception as e:
        return f"EXC: {e}"


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target_j2000": {"ra_deg": RA, "dec_deg": DEC},
        "lcogt_paginated": {},
        "nea_etss": {},
        "crts_metadata": {},
        "mearth_metadata": {},
        "vizier_ps1_counts": {},
        "eso_fors_wfcam_pointings": {},
        "vizier_ukidss_gcs_meta": {},
    }

    # --- 1. LCOGT Science Archive complete pagination (metadata only) ---
    print("1. Paginating LCOGT Science Archive public EXPOSE frames covering target...")
    try:
        all_frames = []
        next_url = "https://archive-api.lco.global/frames/"
        params = {
            "covers": f"POINT({RA} {DEC})",
            "OBSTYPE": "EXPOSE",
            "public": "true",
            "limit": "100",
        }
        pages = 0
        while next_url and pages < 25:
            if pages == 0:
                r = rate_limited_request("GET", next_url, params=params, timeout=30)
            else:
                r = rate_limited_request("GET", next_url, timeout=30)
            r.raise_for_status()
            j = r.json()
            res = j.get("results", [])
            for fr in res:
                all_frames.append({
                    "id": fr.get("id"),
                    "basename": fr.get("basename"),
                    "SITEID": fr.get("SITEID"),
                    "TELID": fr.get("TELID"),
                    "INSTRUME": fr.get("INSTRUME"),
                    "OBJECT": fr.get("OBJECT"),
                    "FILTER": fr.get("FILTER"),
                    "EXPTIME": fr.get("EXPTIME"),
                    "DATE_OBS": fr.get("DATE_OBS"),
                    "PROPID": fr.get("PROPID"),
                    "RLEVEL": fr.get("RLEVEL"),
                })
            next_url = j.get("next")
            pages += 1
            print(f"   LCOGT page {pages}: +{len(res)} frames (cum={len(all_frames)}, next={bool(next_url)})")
            if not res:
                break

        # Summarize all frames and specifically RLEVEL=91 reduced science frames
        groups_all = {}
        r91_by_night = defaultdict(lambda: {"count": 0, "first": None, "last": None, "sites": set(), "filters": set(), "exptimes": set(), "objects": set(), "propids": set()})
        r91_total = 0
        for fr in all_frames:
            k = f"RL{fr['RLEVEL']}|{fr['PROPID']}|{fr['OBJECT']}|{fr['TELID']}|{fr['FILTER']}|{fr['EXPTIME']}"
            g = groups_all.setdefault(k, {"count": 0, "sites": set(), "instruments": set(), "min_date": None, "max_date": None, "nights": set()})
            g["count"] += 1
            if fr["SITEID"]:
                g["sites"].add(fr["SITEID"])
            if fr["INSTRUME"]:
                g["instruments"].add(fr["INSTRUME"])
            d = fr["DATE_OBS"] or ""
            if d:
                if g["min_date"] is None or d < g["min_date"]:
                    g["min_date"] = d
                if g["max_date"] is None or d > g["max_date"]:
                    g["max_date"] = d
                g["nights"].add(d[:10])
            if fr["RLEVEL"] == 91 and fr["OBJECT"] != "auto_focus":
                r91_total += 1
                night = d[:10]
                bn = r91_by_night[night]
                bn["count"] += 1
                if bn["first"] is None or d < bn["first"]:
                    bn["first"] = d
                if bn["last"] is None or d > bn["last"]:
                    bn["last"] = d
                if fr["SITEID"]:
                    bn["sites"].add(fr["SITEID"])
                if fr["FILTER"]:
                    bn["filters"].add(fr["FILTER"])
                if fr["EXPTIME"] is not None:
                    bn["exptimes"].add(fr["EXPTIME"])
                if fr["OBJECT"]:
                    bn["objects"].add(fr["OBJECT"])
                if fr["PROPID"]:
                    bn["propids"].add(fr["PROPID"])

        for k, g in groups_all.items():
            g["sites"] = sorted(g["sites"])
            g["instruments"] = sorted(g["instruments"])
            g["n_nights"] = len(g["nights"])
            del g["nights"]

        night_summary = []
        for night in sorted(r91_by_night.keys()):
            bn = r91_by_night[night]
            night_summary.append({
                "ut_date": night,
                "n_frames": bn["count"],
                "first_obs": bn["first"],
                "last_obs": bn["last"],
                "sites": sorted(bn["sites"]),
                "filters": sorted(bn["filters"]),
                "exptimes": sorted(bn["exptimes"]),
                "objects": sorted(bn["objects"]),
                "propids": sorted(bn["propids"]),
            })

        out["lcogt_paginated"] = {
            "total_frames_all_rlevels": len(all_frames),
            "total_rlevel91_science_frames": r91_total,
            "pages_fetched": pages,
            "truncated": bool(next_url),
            "groups_by_rlevel_prop_obj": groups_all,
            "rlevel91_science_by_ut_date": night_summary,
        }
        print(f"   LCOGT SUMMARY: {len(all_frames)} total frames, {r91_total} RLEVEL=91 science frames across {len(night_summary)} UT dates!")
        for k, g in sorted(groups_all.items()):
            print(f"     {k}: n={g['count']} nights={g['n_nights']} {g['min_date']}..{g['max_date']} sites={g['sites']}")
    except Exception as e:
        out["lcogt_paginated"] = {"error": str(e)}
        print("   LCOGT err:", e)

    # --- 2. NASA Exoplanet Archive ETSS (HATNet_index, bulk_data_download, KELTP, Cluster) ---
    print("2. Checking NASA Exoplanet Archive ETSS pages (HATNet, KELT Praesepe, Cluster, TrES, XO)...")
    etss_urls = {
        "hatnet_index": "https://exoplanetarchive.ipac.caltech.edu/applications/ETSS/HATNet_index.html",
        "bulk_download": "https://exoplanetarchive.ipac.caltech.edu/bulk_data_download/",
        "keltp_doc": "https://exoplanetarchive.ipac.caltech.edu/docs/KELT_Praesepe.html",
        "etss_overview": "https://exoplanetarchive.ipac.caltech.edu/docs/ETSS_overview.html",
        "cluster_doc": "https://exoplanetarchive.ipac.caltech.edu/docs/Cluster.html",
        "hatnet_etss_doc": "https://exoplanetarchive.ipac.caltech.edu/docs/HATNet.html",
    }
    for name, url in etss_urls.items():
        try:
            r = rate_limited_request("GET", url, timeout=20)
            txt = strip_html(r.text)
            out["nea_etss"][name] = {
                "url": r.url,
                "status": r.status_code,
                "length": len(txt),
                "excerpt": txt[:4500],
            }
            print(f"   [ETSS {r.status_code}] {name}: {len(txt)} chars")
        except Exception as e:
            out["nea_etss"][name] = {"url": url, "error": str(e)}

    # --- 3. CRTS / CSDR3 FAQ & coverage metadata (NO flux/mag light curves!) ---
    print("3. Checking CRTS CSDR3 FAQ & image coverage metadata...")
    for name, url in (
        ("faq", "http://nesssi.cacr.caltech.edu/DataRelease/FAQ.html"),
        ("img_coverage_form", "http://nunuku.caltech.edu/cgi-bin/getcssconedb_release_imgN.cgi"),
    ):
        try:
            r = rate_limited_request("GET", url, timeout=20)
            out["crts_metadata"][name] = {
                "url": r.url,
                "status": r.status_code,
                "excerpt": strip_html(r.text)[:3500],
            }
            print(f"   [CRTS {r.status_code}] {name}: {len(r.text)}B")
        except Exception as e:
            out["crts_metadata"][name] = {"error": str(e)}

    # --- 4. MEarth Harvard Dataverse metadata & DR index ---
    print("4. Checking MEarth Harvard Dataverse metadata index (target eligibility & DR index)...")
    try:
        r_dv = rate_limited_request(
            "GET",
            "https://dataverse.harvard.edu/api/search",
            params={"q": "MEarth Data Release", "type": "dataset", "per_page": "15"},
            timeout=20,
        )
        if r_dv.status_code == 200:
            items = r_dv.json().get("data", {}).get("items", [])
            out["mearth_metadata"]["dataverse_datasets"] = [
                {
                    "name": it.get("name"),
                    "global_id": it.get("global_id"),
                    "url": it.get("url"),
                    "published_at": it.get("published_at"),
                    "description": (it.get("description") or "")[:400],
                }
                for it in items
            ]
            print(f"   Harvard Dataverse MEarth datasets found: {len(items)}")
        # Also check MEarth DR10 or DR7 target list index on lweb.cfa.harvard.edu
        for p in ("DR10/", "DR9/", "DR8/", "DR7/", "DR10/mearth2011-2020/"):
            try:
                rm = rate_limited_request("GET", f"https://lweb.cfa.harvard.edu/MEarth/{p}", timeout=15)
                out["mearth_metadata"][f"cfa_{p}"] = {"status": rm.status_code, "excerpt": strip_html(rm.text)[:600]}
                if rm.status_code == 200:
                    print(f"   MEarth CfA {p}: 200 OK")
            except Exception as em:
                out["mearth_metadata"][f"cfa_{p}"] = {"error": str(em)}
    except Exception as e:
        out["mearth_metadata"]["error"] = str(e)

    # --- 5. VizieR Pan-STARRS DR1 (II/349/ps1) detection count metadata ONLY (NO mags) ---
    print("5. Fetching VizieR Pan-STARRS DR1 (II/349/ps1) epoch/detection count row (NO mags)...")
    try:
        r_ps = rate_limited_request(
            "GET",
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "II/349/ps1",
                "-c": f"{RA:.6f} +{DEC:.6f}",
                "-c.rs": "10",
                "-out": "_r,objID,RAJ2000,DEJ2000,Epoch,Ns,Nd,gN,rN,iN,zN,yN",
                "-out.max": "5",
            },
            timeout=30,
        )
        data_lines = [ln for ln in r_ps.text.splitlines() if ln.strip() and not ln.startswith("#")]
        out["vizier_ps1_counts"] = {"url": r_ps.url, "status": r_ps.status_code, "data_lines": data_lines[:10]}
        print("   VizieR PS1 counts:\n" + "\n".join(data_lines[:6]))
    except Exception as e:
        out["vizier_ps1_counts"] = {"error": str(e)}

    # --- 6. VizieR UKIDSS GCS DR9 (II/319/gcs9) static presence/epoch metadata (NO mags) ---
    print("6. Checking VizieR UKIDSS GCS DR9 (II/319/gcs9) & LAS presence (ID/coords/epoch only)...")
    for cat in ("II/319/gcs9", "II/319/las9"):
        try:
            r_u = rate_limited_request(
                "GET",
                "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                params={
                    "-source": cat,
                    "-c": f"{RA:.6f} +{DEC:.6f}",
                    "-c.rs": "10",
                    "-out": "_r,RAJ2000,DEJ2000,Epoch",
                    "-out.max": "5",
                },
                timeout=30,
            )
            dl = [ln for ln in r_u.text.splitlines() if ln.strip() and not ln.startswith("#")]
            out["vizier_ukidss_gcs_meta"][cat] = {"status": r_u.status_code, "data_lines": dl[:10]}
            print(f"   VizieR {cat}: {dl[:5]}")
        except Exception as e:
            out["vizier_ukidss_gcs_meta"][cat] = {"error": str(e)}

    # --- 7. ESO FORS1 & WFCAM exact pointings/dates/separations ---
    print("7. Verifying ESO FORS1 & WFCAM pointing coordinates vs target...")
    ESO_TAP = "https://archive.eso.org/tap_obs/sync"
    out["eso_fors_wfcam_pointings"]["fors1"] = tap_csv(
        ESO_TAP,
        f"SELECT dp_id, instrument, prog_id, object, date_obs, exposure, filter_path, ra, dec "
        f"FROM dbo.raw "
        f"WHERE ra BETWEEN {RA-0.15} AND {RA+0.15} AND dec BETWEEN {DEC-0.15} AND {DEC+0.15} "
        f"AND instrument = 'FORS1' AND dp_cat = 'SCIENCE'",
    )
    out["eso_fors_wfcam_pointings"]["wfcam_epochs"] = tap_csv(
        ESO_TAP,
        f"SELECT dp_id, object, date_obs, exposure, ra, dec, tpl_id, obs_name "
        f"FROM dbo.raw "
        f"WHERE ra BETWEEN {RA-0.15} AND {RA+0.15} AND dec BETWEEN {DEC-0.15} AND {DEC+0.15} "
        f"AND instrument = 'WFCAM' AND dp_cat = 'SCIENCE' ORDER BY date_obs",
    )
    print("   ESO FORS1:\n" + out["eso_fors_wfcam_pointings"]["fors1"][:600])

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
