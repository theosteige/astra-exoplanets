#!/usr/bin/env python3
"""
Targeted metadata-only audit of:
1. Complete SIMBAD aliases and linked bibliography for Kepler-296 & planets (OIDs 7822642, 8584142-8584146).
2. Clean VizieR queries for stellar parameters, binary multiplicity, packed-system/TB predictions,
   independent/ML/citizen-science candidate catalogs, and pre-Q13 (Q1-Q12) TTV summary catalogs ONLY.
3. ESA Gaia DR3/DR4 schema & astrometry check for Kepler-296.
4. H Company blog ("A thousand pairs of eyes on the sky") + Exoplanet.eu clean metadata archival record.

BLINDING POLICY:
- Strictly metadata and published planet claims only.
- Explicitly DOES NOT fetch or inspect Holczer 2016, Ofir 2018, Gajdos 2019, Judkovsky 2024,
  or any Q13-Q17 transit-time / TTV / TDV numerical tables or significance metrics.
"""

import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw")
os.makedirs(OUT_DIR, exist_ok=True)
HEADERS = {"User-Agent": "bib296-metadata-audit/1.0"}

RA0 = 286.5400278
DEC0 = 49.4372614
OIDS = [7822642, 8584142, 8584143, 8584144, 8584145, 8584146]


def fetch_text(url, timeout=25):
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")[:300]
        raise RuntimeError(f"HTTP {e.code}: {body}") from e


def simbad_tap(adql):
    url = (
        "https://simbad.harvard.edu/simbad/sim-tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY="
        + urllib.parse.quote(adql)
    )
    return json.loads(fetch_text(url, timeout=30))


def parse_vizier_tsv(tsv_text):
    tables = []
    cur_res = None
    cur_header = None
    cur_rows = []
    skip_units = 0
    for raw_ln in tsv_text.splitlines():
        if raw_ln.startswith("#RESOURCE="):
            if cur_header is not None:
                tables.append({"resource": cur_res, "columns": cur_header, "rows": cur_rows})
                cur_header, cur_rows = None, []
            cur_res = raw_ln.split("=", 1)[1].strip()
            continue
        if raw_ln.startswith("#") or not raw_ln.strip():
            continue
        parts = [p.strip() for p in raw_ln.split("\t")]
        if cur_header is None:
            cur_header = parts
            skip_units = 2
            continue
        if skip_units > 0:
            skip_units -= 1
            continue
        if len(parts) == len(cur_header):
            cur_rows.append(dict(zip(cur_header, parts)))
    if cur_header is not None:
        tables.append({"resource": cur_res, "columns": cur_header, "rows": cur_rows})
    return tables


def vizier_asu(source, params, filter_needles=None):
    url = (
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source="
        + urllib.parse.quote(source)
        + "&"
        + params
    )
    txt = fetch_text(url, timeout=25)
    tables = parse_vizier_tsv(txt)
    if filter_needles:
        filtered = []
        for t in tables:
            total = len(t["rows"])
            matched = [
                r for r in t["rows"]
                if any(n.lower() in json.dumps(r).lower() for n in filter_needles)
            ]
            filtered.append({
                "resource": t["resource"],
                "columns": t["columns"],
                "total_rows_scanned": total,
                "matched_rows": matched[:50],
            })
        return {"url": url, "tables": filtered}
    return {"url": url, "tables": tables}


def main():
    report = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    # 1. SIMBAD full aliases and bibliography for Kepler-296 + planets
    oid_list = ",".join(str(x) for x in OIDS)
    try:
        report["simbad_aliases"] = simbad_tap(
            f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id"
        )
    except Exception as e:
        report["simbad_aliases"] = {"error": str(e)}

    try:
        report["simbad_bibliography"] = simbad_tap(
            "SELECT DISTINCT ref.bibcode, ref.year, ref.journal, ref.title "
            "FROM has_ref JOIN ref ON has_ref.oidbibref = ref.oidbib "
            f"WHERE has_ref.oidref IN ({oid_list}) "
            "ORDER BY ref.year DESC, ref.bibcode ASC"
        )
    except Exception as e:
        report["simbad_bibliography"] = {"error": str(e)}

    # Also check if any SIMBAD object matches Kepler-296 g or KOI-1422.06
    try:
        report["simbad_any_sixth_check"] = simbad_tap(
            "SELECT basic.oid, basic.main_id, basic.otype_txt, ident.id "
            "FROM basic JOIN ident ON basic.oid = ident.oidref "
            "WHERE ident.id LIKE 'Kepler-296%' OR ident.id LIKE 'KOI-1422%' OR ident.id LIKE 'K01422%'"
        )
    except Exception as e:
        report["simbad_any_sixth_check"] = {"error": str(e)}

    # 2. VizieR coordinate & exact-match safe catalogs (stellar + non-Q13-Q17 prior art)
    coord = f"{RA0}%20%2B{DEC0}"
    needles = ["1422", "11497958", "Kepler-296", "296"]
    viz_jobs = {
        # Stellar & binary host catalogs
        "berger2018_gaia": ("J/ApJ/866/99", f"-c={coord}&-c.rs=5&-out.max=10", None),
        "berger2020_gkspc": ("J/AJ/159/280", f"-c={coord}&-c.rs=5&-out.max=10", None),
        "mann2017_gold_std": ("J/AJ/153/267", "-out.max=500", needles),
        "sullivan2022_binaries_ii": ("J/AJ/164/152", "-out.max=500", needles),
        "cartier2015_hst": ("J/ApJ/804/97", "-out.max=500", needles),
        "barclay2015_k296": ("J/ApJ/809/7", "-out.max=100", None),
        "torres2015_hz": ("J/ApJ/800/99", "-out.max=500", needles),
        "dressing2015_mdwarfs": ("J/ApJ/807/45", f"-c={coord}&-c.rs=5&-out.max=10", None),
        "morton2016_vespa": ("J/ApJ/822/86", f"-c={coord}&-c.rs=5&-out.max=20", None),
        "furlan2017_table9": ("J/AJ/153/71/table9", "-out.max=5000", ["1422"]),
        # Packed-system / Titius-Bode predictions
        "bovaird2013_tb": ("J/MNRAS/435/1126", "-out.max=2000", ["1422", "296"]),
        "bovaird2015_tb_all": ("J/MNRAS/448/3608", "-out.max=2000", ["1422", "296"]),
        "huang_bakos2014_tb": ("J/MNRAS/442/674", "-out.max=2000", ["1422", "296"]),
        # Independent / ML / Citizen science candidate catalogs
        "kunimoto2020_new_cands": ("J/AJ/159/124", "-out.max=500", ["11497958", "1422", "296"]),
        "valizadegan2022_exominer": ("J/ApJ/926/120", "-out.max=5000", ["11497958", "1422", "296"]),
        "shallue_vanderburg2018": ("J/AJ/155/94", "-out.max=1000", ["11497958", "1422", "296"]),
        "planet_hunters_schmitt2014": ("J/AJ/148/28", "-out.max=1000", ["11497958", "1422", "296"]),
        "planet_hunters_wang2015": ("J/ApJ/815/127", "-out.max=1000", ["11497958", "1422", "296"]),
        # Pre-Q13 (Q1-Q12) TTV summary catalogs ONLY!
        "mazeh2013_q1_q12_table1": ("J/ApJS/208/16/table1", "-out.max=5000", ["1422"]),
        "xie2013_q1_q12": ("J/ApJS/208/22", "-out.max=1000", ["1422", "296"]),
        "xie2014_q1_q12": ("J/ApJS/210/25", "-out.max=1000", ["1422", "296"]),
        "hadden_lithwick2014_q1_q12": ("J/ApJ/787/80", "-out.max=1000", ["1422", "296"]),
    }
    viz_out = {}
    for k, (src, params, fneed) in viz_jobs.items():
        try:
            viz_out[k] = vizier_asu(src, params, filter_needles=fneed)
        except Exception as e:
            viz_out[k] = {"source": src, "error": str(e)[:250]}
    report["vizier_targeted"] = viz_out

    # 3. ESA Gaia DR3 & DR4 check (astrometry/multiplicity metadata only)
    gaia_out = {}
    for label, sql in [
        (
            "gaia_dr3_source",
            "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, "
            "ruwe, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, non_single_star, astrometric_excess_noise, "
            "astrometric_excess_noise_sig, teff_gspphot, logg_gspphot "
            "FROM gaiadr3.gaia_source WHERE source_id = 2132069633148965888"
        ),
        (
            "gaia_dr4_source_check",
            "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, non_single_star "
            "FROM gaiadr4.gaia_source WHERE source_id = 2132069633150278400"
        ),
    ]:
        u = (
            "https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY="
            + urllib.parse.quote(sql)
        )
        try:
            gaia_out[label] = json.loads(fetch_text(u, timeout=20))
        except Exception as e:
            gaia_out[label] = {"error": str(e)[:250]}
    report["esa_gaia"] = gaia_out

    # 4. Exoplanet.eu clean metadata record
    eu_u = (
        "http://voparis-tap-planeto.obspm.fr/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY="
        + urllib.parse.quote(
            "SELECT target_name, star_name, alt_target_name, detection_type, publication_status, "
            "discovered, updated, bib_reference, remarks, star_teff, star_radius, star_mass, star_distance "
            "FROM exoplanet.epn_core WHERE target_name LIKE 'Kepler-296%' OR star_name LIKE 'Kepler-296%'"
        )
    )
    try:
        report["exoplanet_eu_kepler296"] = json.loads(fetch_text(eu_u, timeout=20))
    except Exception as e:
        report["exoplanet_eu_kepler296"] = {"error": str(e)[:250]}

    # 5. H Company blog clean metadata record
    try:
        html = fetch_text("https://hcompany.ai/blog/a-thousand-pairs-of-eyes", timeout=20)
        text = re.sub(
            r"\s+", " ",
            re.sub(r"<[^>]+>", " ", re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", html, flags=re.S | re.I))
        )
        report["h_company_blog"] = {
            "url": "https://hcompany.ai/blog/a-thousand-pairs-of-eyes",
            "mentions_kepler_296_or_koi1422_or_kic11497958_or_tic243271945": bool(
                re.search(r"kepler[-\s]?296|1422|11497958|243271945", text, re.I)
            ),
            "published_candidates_mentioned": sorted(set(re.findall(r"\bTOI-\d+\b|\bKOI-\d+\b|\bKepler-\d+\b", text))),
            "summary_excerpt": text[text.find("A thousand pairs of eyes"):text.find("A thousand pairs of eyes") + 2500] if "A thousand pairs of eyes" in text else text[:2000],
        }
    except Exception as e:
        report["h_company_blog"] = {"error": str(e)[:250]}

    out_path = os.path.join(OUT_DIR, "simbad_bib_and_prior_art.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
    print(f"Wrote {out_path} ({os.path.getsize(out_path)} bytes)")


if __name__ == "__main__":
    main()
