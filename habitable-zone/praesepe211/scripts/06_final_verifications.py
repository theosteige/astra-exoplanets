"""Final targeted metadata verifications (STRICTLY metadata/index pages only; NEVER fetches light-curve files):
1. NASA Exoplanet Archive ETSS holdings page + bulk_data_download ETSS section (exact HATNet fields, KELT Praesepe, Cluster, TrES, XO)
2. MEarth DR10 north2011-2020 HTML index page ONLY (parses star index table; NEVER downloads any lc/ or charts/ file)
3. LCOGT verify if any public EXPOSE frames exist before 2018-02-03T12:08:50Z (confirm no silent 100-row truncation)
4. CRTS Telescopes.html metadata (pure instrument/footprint doc, NO photometry queries)
5. ESO dbo.raw WFCAM exact filter/instrument metadata for Nov 2006 & May 2009 epochs
6. CADC DSS/POSS historical plate epoch metadata (pure plate date/bandpass metadata, NO pixels)
"""

import os
import re
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import rate_limited_request, save_json, get_total_bytes

RA = 130.146463
DEC = 18.796941
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "06_final_verifications.json")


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
        "nea_etss_holdings": {},
        "mearth_target_index": {},
        "lcogt_before_2018_02_03": {},
        "crts_telescopes_meta": {},
        "eso_wfcam_filters": {},
        "cadc_dss_poss_dates": {},
    }

    # --- 1. NEA ETSS holdings & bulk_data_download ETSS section ---
    print("1. Fetching NEA ETSS holdings links & ETSS bulk download section...")
    try:
        r_hi = rate_limited_request("GET", "https://exoplanetarchive.ipac.caltech.edu/applications/ETSS/HATNet_index.html", timeout=20)
        holdings_links = [
            m for m in re.findall(r'href=["\']([^"\']+)["\']', r_hi.text)
            if any(k in m.lower() for k in ("holding", "hatnet", "etss", "kelt", "cluster"))
        ]
        out["nea_etss_holdings"]["hatnet_index_links"] = sorted(set(holdings_links))

        # Check the specific holdings link referenced by HATNet_index.html
        for lnk in sorted(set(holdings_links)):
            if "holding" in lnk.lower() or "hatnet_fields" in lnk.lower() or "docs/" in lnk.lower():
                if lnk.startswith("http"):
                    full = lnk
                elif lnk.startswith("/"):
                    full = "https://exoplanetarchive.ipac.caltech.edu" + lnk
                else:
                    full = "https://exoplanetarchive.ipac.caltech.edu/applications/ETSS/" + lnk
                if "exofop" in full.lower():
                    continue
                try:
                    rh = rate_limited_request("GET", full, timeout=20)
                    txt = strip_html(rh.text)
                    out["nea_etss_holdings"][f"page_{lnk}"] = {"url": rh.url, "status": rh.status_code, "len": len(txt), "excerpt": txt[:4000]}
                    print(f"   [NEA {rh.status_code}] {lnk} ({len(txt)} chars)")
                except Exception as eh:
                    out["nea_etss_holdings"][f"page_{lnk}"] = {"error": str(eh)}

        # Also check bulk_data_download ETSS section (from HATNet/KELT onward)
        r_bd = rate_limited_request("GET", "https://exoplanetarchive.ipac.caltech.edu/bulk_data_download/", timeout=20)
        txt_bd = strip_html(r_bd.text)
        idx = txt_bd.find("Exoplanet Transit Survey")
        if idx == -1:
            idx = txt_bd.rfind("HATNet")
        out["nea_etss_holdings"]["bulk_download_etss_excerpt"] = txt_bd[max(0, idx - 200):idx + 4500] if idx != -1 else txt_bd[-4500:]
    except Exception as e:
        out["nea_etss_holdings"]["error"] = str(e)

    # --- 2. MEarth DR10 north2011-2020 HTML index ONLY (NEVER downloads any lc/ or charts/ file) ---
    print("2. Checking MEarth DR10 north2011-2020 HTML index page ONLY (zero light-curve downloads)...")
    try:
        r_m10 = rate_limited_request("GET", "https://lweb.cfa.harvard.edu/MEarth/DR10/north2011-2020/", timeout=30)
        html = r_m10.text
        # Parse target identifiers listed in the index HTML table
        lc_hrefs = re.findall(r'href=["\'](lc/[^"\']+)["\']', html)
        unique_targets = sorted(set(h.split("/")[1].split("_tel")[0] for h in lc_hrefs if "/" in h))
        matches_0840 = [t for t in unique_targets if "0840" in t or "0839" in t or "0841" in t]
        # Also search full index HTML rows for 0840 or 08 40 or 08:40 or 130.1
        tr_matches = []
        for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", html, flags=re.S | re.I):
            plain = strip_html(tr)
            if any(tok in plain for tok in ("0840", "08 40", "08:40", "130.14", "130.15", "211904757")):
                tr_matches.append(plain[:300])
        out["mearth_target_index"]["dr10_north"] = {
            "url": r_m10.url,
            "status": r_m10.status_code,
            "index_html_bytes": len(r_m10.content),
            "total_unique_targets_in_index": len(unique_targets),
            "total_lc_entries_in_index": len(lc_hrefs),
            "targets_near_ra_08h39_08h41": matches_0840,
            "exact_084035_present": any("084035" in t for t in unique_targets),
            "table_rows_matching_0840": tr_matches[:20],
        }
        print(f"   MEarth DR10 North index: {len(unique_targets)} unique targets; RA 08h39-08h41 matches: {matches_0840}")

        # Also check MEarth DR6/DR5/DR4/DR3/DR2/DR1 or north2008-2010 if present
        r_mroot = rate_limited_request("GET", "https://lweb.cfa.harvard.edu/MEarth/DR10/north2008-2010/", timeout=15)
        out["mearth_target_index"]["dr10_north2008_2010_status"] = r_mroot.status_code
    except Exception as e:
        out["mearth_target_index"]["error"] = str(e)
        print("   MEarth err:", e)

    # --- 3. LCOGT verify earlier frames before 2018-02-03T12:08:50Z ---
    print("3. Checking LCOGT for any public EXPOSE frames before 2018-02-03T12:08:50Z...")
    try:
        all_earlier = []
        end_ts = "2018-02-03T12:08:50"
        pages = 0
        seen = set()
        while pages < 12:
            r_lco = rate_limited_request(
                "GET",
                "https://archive-api.lco.global/frames/",
                params={
                    "covers": f"POINT({RA} {DEC})",
                    "OBSTYPE": "EXPOSE",
                    "public": "true",
                    "end": end_ts,
                    "limit": "100",
                },
                timeout=30,
            )
            r_lco.raise_for_status()
            res = r_lco.json().get("results", [])
            new_only = [fr for fr in res if fr.get("id") not in seen]
            for fr in new_only:
                seen.add(fr.get("id"))
                all_earlier.append({
                    k: fr.get(k) for k in ("id", "basename", "SITEID", "TELID", "INSTRUME", "OBJECT", "FILTER", "EXPTIME", "DATE_OBS", "PROPID", "RLEVEL")
                })
            pages += 1
            print(f"   LCOGT earlier page {pages}: +{len(new_only)} frames (cum={len(all_earlier)}, end={end_ts})")
            if len(res) < 100 or not new_only:
                break
            end_ts = min(fr["DATE_OBS"] for fr in new_only if fr.get("DATE_OBS")).replace("Z", "")

        by_grp = {}
        r91_nights = {}
        for fr in all_earlier:
            k = f"RL{fr['RLEVEL']}|{fr['PROPID']}|{fr['OBJECT']}|{fr['TELID']}|{fr['FILTER']}|{fr['EXPTIME']}"
            g = by_grp.setdefault(k, {"count": 0, "min_date": None, "max_date": None, "sites": set(), "nights": set()})
            g["count"] += 1
            d = fr["DATE_OBS"] or ""
            if d:
                g["min_date"] = d if g["min_date"] is None or d < g["min_date"] else g["min_date"]
                g["max_date"] = d if g["max_date"] is None or d > g["max_date"] else g["max_date"]
                g["nights"].add(d[:10])
                if fr["RLEVEL"] == 91 and fr["OBJECT"] != "auto_focus":
                    bn = r91_nights.setdefault(d[:10], {"n_frames": 0, "first": d, "last": d, "sites": set(), "objects": set(), "filters": set(), "exptimes": set()})
                    bn["n_frames"] += 1
                    bn["first"] = min(bn["first"], d)
                    bn["last"] = max(bn["last"], d)
                    if fr["SITEID"]:
                        bn["sites"].add(fr["SITEID"])
                    if fr["OBJECT"]:
                        bn["objects"].add(fr["OBJECT"])
                    if fr["FILTER"]:
                        bn["filters"].add(fr["FILTER"])
                    if fr["EXPTIME"] is not None:
                        bn["exptimes"].add(fr["EXPTIME"])
            if fr["SITEID"]:
                g["sites"].add(fr["SITEID"])
        for k, g in by_grp.items():
            g["sites"] = sorted(g["sites"])
            g["n_nights"] = len(g["nights"])
            del g["nights"]
        r91_night_list = []
        for nd in sorted(r91_nights.keys()):
            bn = r91_nights[nd]
            r91_night_list.append({
                "ut_date": nd,
                "n_frames": bn["n_frames"],
                "first_obs": bn["first"],
                "last_obs": bn["last"],
                "sites": sorted(bn["sites"]),
                "objects": sorted(bn["objects"]),
                "filters": sorted(bn["filters"]),
                "exptimes": sorted(bn["exptimes"]),
            })
        out["lcogt_before_2018_02_03"] = {
            "total_earlier_unique_frames": len(all_earlier),
            "pages_fetched": pages,
            "groups": by_grp,
            "rlevel91_science_by_ut_date": r91_night_list,
        }
        for k, g in sorted(by_grp.items()):
            print(f"     EARLIER {k}: n={g['count']} nights={g['n_nights']} {g['min_date']}..{g['max_date']} sites={g['sites']}")
    except Exception as e:
        out["lcogt_before_2018_02_03"]["error"] = str(e)
        print("   LCOGT earlier err:", e)

    # --- 4. CRTS Telescopes.html metadata ---
    print("4. Fetching CRTS Telescopes.html metadata...")
    try:
        r_ct = rate_limited_request("GET", "http://crts.caltech.edu/Telescopes.html", timeout=20)
        out["crts_telescopes_meta"] = {"url": r_ct.url, "status": r_ct.status_code, "excerpt": strip_html(r_ct.text)[:3000]}
        print(f"   CRTS Telescopes: {r_ct.status_code} ({len(r_ct.text)}B)")
    except Exception as e:
        out["crts_telescopes_meta"] = {"error": str(e)}

    # --- 5. ESO WFCAM exact filter/instrument columns ---
    print("5. Querying ESO dbo.raw WFCAM filter/template metadata...")
    ESO_TAP = "https://archive.eso.org/tap_obs/sync"
    out["eso_wfcam_filters"]["wfcam_rows"] = tap_csv(
        ESO_TAP,
        f"SELECT dp_id, object, date_obs, exposure, filter_path, tpl_id, prog_id, ra, dec, release_date "
        f"FROM dbo.raw "
        f"WHERE ra BETWEEN {RA-0.15} AND {RA+0.15} AND dec BETWEEN {DEC-0.15} AND {DEC+0.15} "
        f"AND instrument = 'WFCAM' AND dp_cat = 'SCIENCE' ORDER BY date_obs",
    )
    print("   ESO WFCAM rows:", max(0, len(out["eso_wfcam_filters"]["wfcam_rows"].splitlines()) - 1))

    # --- 6. CADC DSS/POSS historical plate dates ---
    print("6. Querying CADC TAP for DSS/POSS historical plate dates covering target...")
    CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    out["cadc_dss_poss_dates"] = tap_csv(
        CADC_TAP,
        f"SELECT o.collection, o.instrument_name, o.observationID, p.energy_bandpassName, "
        f"p.time_bounds_lower, p.time_exposure, p.position_sampleSize "
        f"FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        f"WHERE INTERSECTS(CIRCLE('ICRS', {RA}, {DEC}, 0.002), p.position_bounds) = 1 "
        f"AND o.collection = 'DSS' "
        f"ORDER BY p.time_bounds_lower",
    )
    print("   CADC DSS/POSS:\n" + out["cadc_dss_poss_dates"][:800])

    out["network_bytes_this_script"] = get_total_bytes()
    sha = save_json(OUT_PATH, out)
    print(f"Saved {OUT_PATH} (sha256={sha}, net_bytes={get_total_bytes()})")


if __name__ == "__main__":
    main()
