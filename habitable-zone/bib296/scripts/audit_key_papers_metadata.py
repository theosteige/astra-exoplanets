#!/usr/bin/env python3
"""
Targeted metadata-only audit of key papers from the 134-paper SIMBAD bibliography:
1. Fetch SIMBAD ref.abstract + metadata for selected key bibcodes (stellar/host,
   packed-system/Titius-Bode, pre-Q13 TTVs, ML/citizen science, dynamics, and
   published-claim verification for Q1-Q17 papers WITHOUT inspecting any Q13-Q17
   numerical transit/TTV measurements or time series).
2. Query VizieR strictly for pre-Q13 TTV summary tables (Ford 2011/2012, Steffen 2012,
   Mazeh 2013 table1 summary ONLY - no individual transit times), stellar/binary tables
   (Berger 2018/2020, Sullivan 2022/2023/2024, Gaidos 2016, Gilliland 2015, Cartier 2015,
   Barclay 2015, Torres 2015, Mann 2017, Swift 2015), and Titius-Bode / lost-planet
   catalogs (Bovaird 2013/2015, Schmitt 2017, Lara 2020, 2025MNRAS.538.2730K).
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

KEY_BIBCODES = [
    # Host, binary, and stellar parameters
    "2012ApJ...750L..37M",  # Muirhead et al. 2012
    "2012AJ....144..165H",  # Horch et al. 2012 (DSSI speckle)
    "2014ApJ...784...44L",  # Lissauer et al. 2014 (validation II)
    "2014ApJ...784...45R",  # Rowe et al. 2014 (validation III)
    "2015AJ....149...24G",  # Gilliland et al. 2015 (HST imaging)
    "2015ApJ...800...99T",  # Torres et al. 2015 (BLENDER 12 HZ planets)
    "2015ApJ...804...97C",  # Cartier et al. 2015 (HST KOI-1422)
    "2015ApJ...809....7B",  # Barclay et al. 2015 (5 planets orbit primary)
    "2015ApJS..218...26S",  # Swift et al. 2015 (Cool KOIs VIII)
    "2016MNRAS.457.2877G",  # Gaidos et al. 2016 (Kepler M dwarfs)
    "2016AJ....152....8K",  # Kraus et al. 2016
    "2017AJ....153...71F",  # Furlan et al. 2017
    "2017AJ....153..117H",  # Hirsch et al. 2017
    "2017AJ....153..267M",  # Mann et al. 2017
    "2022ApJ...935..141S",  # Sullivan & Kraus 2022 I
    "2022AJ....164..138S",  # Sullivan et al. 2022 II
    "2023AJ....165..177S",  # Sullivan et al. 2023 III
    "2024AJ....168..129S",  # Sullivan et al. 2024 IV
    # Pre-Q13 TTVs & activity/spot TTV confounders
    "2011ApJS..197....2F",  # Ford et al. 2011 (Q1-Q2 TTVs)
    "2012ApJ...756..185F",  # Ford et al. 2012 (Q1-Q6 TTVs V)
    "2012ApJ...756..186S",  # Steffen et al. 2012 (Q1-Q6 TTVs VI)
    "2013ApJS..208...16M",  # Mazeh et al. 2013 (Q1-Q12 TTVs VIII)
    "2015ApJ...807..170H",  # Holczer et al. 2015 (spot-induced TTVs)
    "2016MNRAS.455.3110A",  # Armstrong et al. 2016 (superflares/rotation/activity)
    # Q1-Q17 TTV/TDV papers (STRICTLY abstract/published-claim check ONLY, NO data tables!)
    "2016ApJS..225....9H",  # Holczer et al. 2016
    "2019AJ....157..171K",  # Kane et al. 2019
    "2019RAA....19...41G",  # Gajdos et al. 2019
    "2020AJ....159..207B",  # Bashi / Shahaf / etc. 2020 TDVs
    "2024AJ....167..103J",  # Judkovsky et al. 2024
    # Packed-system / Titius-Bode / dynamics / lost planets / ML
    "2015MNRAS.448.3608B",  # Bovaird, Lineweaver & Jacobsen 2015
    "2016MNRAS.455.2980B",  # Becker & Adams 2016
    "2017MNRAS.466.1555B",  # Bazso et al. 2017 (dynamics in binaries)
    "2017MNRAS.468..549B",  # Becker & Adams 2017 (unseen perturbers)
    "2017AJ....153..180S",  # Schmitt et al. 2017 (search for lost planets)
    "2017MNRAS.465.2634A",  # Armstrong et al. 2017 (SOM)
    "2020AJ....159...80Q",  # Quarles et al. 2020 (binary stability)
    "2020PASJ...72...24L",  # Lara et al. 2020 (Titius-Bode reliability)
    "2021MNRAS.504.5327A",  # Armstrong et al. 2021 (ML 50 validated)
    "2024AJ....167..271V",  # Volk / etc. 2024 (stable vs unstable compact architectures)
    "2025MNRAS.538.2730K",  # 2025 Titius-Bode paper
    "2026MNRAS.545f2230Z",  # 2026 N-body binary discs
]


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


def vizier_asu(source, params, filter_regex=None):
    url = (
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source="
        + urllib.parse.quote(source)
        + "&"
        + params
    )
    txt = fetch_text(url, timeout=25)
    tables = parse_vizier_tsv(txt)
    if filter_regex:
        rx = re.compile(filter_regex, re.I)
        out = []
        for t in tables:
            matched = [r for r in t["rows"] if rx.search(json.dumps(r))]
            out.append({
                "resource": t["resource"],
                "columns": t["columns"],
                "total_rows_scanned": len(t["rows"]),
                "matched_rows": matched[:40],
            })
        return {"url": url, "tables": out}
    return {"url": url, "tables": tables}


def main():
    report = {"generated_utc": datetime.now(timezone.utc).isoformat()}

    # 1. Fetch SIMBAD abstracts + DOIs for key bibcodes
    bib_in = ",".join(f"'{b}'" for b in KEY_BIBCODES)
    q = f"SELECT bibcode, journal, doi, title, abstract FROM ref WHERE bibcode IN ({bib_in}) ORDER BY bibcode DESC"
    try:
        report["simbad_key_abstracts"] = simbad_tap(q)
    except Exception as e:
        report["simbad_key_abstracts"] = {"error": str(e)}

    # 2. Safe VizieR table checks (strictly stellar/binary, TB/lost-planets, and PRE-Q13 TTV summaries ONLY)
    exact_rx = r"\b1422(?:\.\d+)?\b|\b11497958\b|Kepler-296"
    jobs = {
        # Stellar/binary catalogs (using exact KOI/KIC parameter or small full-table filter)
        "berger2018_gaia": ("J/ApJ/866/99/table1", "KIC=11497958", None),
        "berger2020_gkspc": ("J/AJ/159/280/table2", "KIC=11497958", None),
        "gaidos2016_mdwarfs": ("J/MNRAS/457/2877", "KIC=11497958", None),
        "mann2017_gold_std": ("J/AJ/153/267", "-out.max=500", exact_rx),
        "sullivan2022_i": ("J/ApJ/935/141", "-out.max=500", exact_rx),
        "sullivan2022_ii": ("J/AJ/164/138", "-out.max=500", exact_rx),
        "sullivan2023_iii": ("J/AJ/165/177", "-out.max=500", exact_rx),
        "sullivan2024_iv": ("J/AJ/168/129", "-out.max=500", exact_rx),
        "cartier2015_hst": ("J/ApJ/804/97", "-out.max=500", exact_rx),
        "gilliland2015_hst": ("J/AJ/149/24", "-out.max=500", exact_rx),
        "torres2015_hz": ("J/ApJ/800/99", "-out.max=500", exact_rx),
        "swift2015_cool_kois": ("J/ApJS/218/26", "-out.max=500", exact_rx),
        # Pre-Q13 TTV summary catalogs ONLY!
        "ford2011_q1q2_ttv": ("J/ApJS/197/2", "-out.max=2000", exact_rx),
        "ford2012_q1q6_ttv": ("J/ApJ/756/185", "-out.max=2000", exact_rx),
        "steffen2012_q1q6_ttv": ("J/ApJ/756/186", "-out.max=2000", exact_rx),
        "mazeh2013_q1q12_table1": ("J/ApJS/208/16/table1", "KOI=1422*", None),
        # Spot/activity & rotation
        "armstrong2016_activity": ("J/MNRAS/455/3110", "-out.max=500", exact_rx),
        # Lost planets / TB / ML
        "schmitt2017_lost_planets": ("J/AJ/153/180", "-out.max=500", exact_rx),
        "armstrong2021_ml50": ("J/MNRAS/504/5327", "-out.max=500", exact_rx),
        "bovaird2013_tb": ("J/MNRAS/435/1126", "-out.max=2000", exact_rx),
        "bovaird2015_tb": ("J/MNRAS/448/3608", "-out.max=2000", exact_rx),
        "lara2020_tb": ("J/PASJ/72/24", "-out.max=2000", exact_rx),
        "tb2025_mnras": ("J/MNRAS/538/2730", "-out.max=2000", exact_rx),
    }
    viz = {}
    for k, (src, params, rx) in jobs.items():
        try:
            viz[k] = vizier_asu(src, params, filter_regex=rx)
        except Exception as e:
            viz[k] = {"source": src, "error": str(e)[:250]}
    report["vizier_key_tables"] = viz

    out_path = os.path.join(OUT_DIR, "key_papers_metadata.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
    print(f"Wrote {out_path} ({os.path.getsize(out_path)} bytes)")


if __name__ == "__main__":
    main()
