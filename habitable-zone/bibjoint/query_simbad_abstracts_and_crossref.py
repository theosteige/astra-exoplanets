#!/usr/bin/env python3
"""Fetch verified abstracts and metadata from SIMBAD Harvard TAP (ref table)
and Crossref API (api.crossref.org/works/<doi>) for all key papers citing our 3 targets.
Sanctioned anonymous public APIs only; strictly avoids arxiv.org, OpenAlex, MAST, ExoFOP, NEA, ESA TAP.
"""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
UA = {"User-Agent": "bibjoint-metadata-audit/1.0 (anonymous)"}

BIBCODES = [
    "2019ApJS..244...11K",
    "2020AJ....159..154Z",
    "2021AJ....162..259Z",
    "2024ApJS..271...48G",
    "2021A&A...650A.188A",
    "2019A&A...621A.126D",
    "2024A&A...684A...9S",
    "2024A&A...689A..32M",
    "2025A&A...700A.146M",
    "2025A&A...693A.228C",
    "2024A&A...689A.302G",
    "2024AJ....167..174C",
    "2026AJ....172...40C",
    "2019A&A...623A..72K",
    "2025A&A...697A.225K",
    "2025AJ....170..225B",
    "2023MNRAS.520.5283G",
    "2021RAA....21..292W",
    "2020A&A...635A..43R",
    "2018RNAAS...2...28L",
    "2023MNRAS.523..474I",
]


def tap_query(adql: str) -> list[dict]:
    data = urllib.parse.urlencode({
        "request": "doQuery",
        "lang": "adql",
        "format": "json",
        "query": adql,
    }).encode("utf-8")
    req = urllib.request.Request(SIMBAD_TAP, data=data, headers=UA)
    with urllib.request.urlopen(req, timeout=30) as resp:
        res = json.loads(resp.read().decode("utf-8"))
    cols = [m["name"] for m in res.get("metadata", [])]
    return [dict(zip(cols, r)) for r in res.get("data", [])]


def main() -> None:
    in_clause = ", ".join(f"'{b}'" for b in BIBCODES)
    q = f"""
    SELECT bibcode, "year" AS pub_year, journal, volume, page, title, doi, abstract
    FROM ref
    WHERE bibcode IN ({in_clause})
    ORDER BY bibcode DESC
    """
    rows = tap_query(q)

    # Also query SIMBAD has_ref to check whether ANY of our 3 targets is linked to
    # LaCourse & Jacobs (2018), Reinhold & Hekker (2020), or Incha et al. (2023)
    check_bibs = ("2018RNAAS...2...28L", "2020A&A...635A..43R", "2023MNRAS.523..474I")
    extra_links = tap_query(f"""
        SELECT b.main_id, r.bibcode, hr.ref_raw_id
        FROM has_ref AS hr
        JOIN ref AS r ON hr.oidbibref = r.oidbib
        JOIN basic AS b ON hr.oidref = b.oid
        WHERE hr.oidref IN (15302325, 17421198, 1713683, 17422325, 17422289, 17189467)
          AND r.bibcode IN ({", ".join(f"'{x}'" for x in check_bibs)})
    """)

    # Fetch Crossref authors for each paper with a DOI
    for r in rows:
        doi = r.get("doi")
        if doi:
            try:
                url = f"https://api.crossref.org/works/{urllib.parse.quote(doi)}"
                req = urllib.request.Request(url, headers=UA)
                with urllib.request.urlopen(req, timeout=20) as resp:
                    cr = json.loads(resp.read().decode("utf-8")).get("message", {})
                authors = [f"{a.get('family', '')}" for a in cr.get("author", [])[:5]]
                r["first_authors"] = authors
                r["author_count"] = len(cr.get("author", []))
            except Exception as e:
                r["crossref_error"] = str(e)
            time.sleep(0.15)

    out = {
        "queried_utc": datetime.now(timezone.utc).isoformat(),
        "papers": rows,
        "simbad_links_to_single_transit_and_k2_rot": extra_links,
    }
    out_path = Path("bibjoint/receipts/simbad_abstracts_crossref.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    print("SIMBAD links to LaCourse2018/Reinhold2020/Incha2023:", extra_links)
    for r in rows:
        print(f"=== {r['bibcode']} ({r.get('first_authors')}) | {r['doi']} ===")
        print(f"  Title: {r['title']}")
        abs_t = (r.get("abstract") or "")[:360].replace("\n", " ")
        print(f"  Abs: {abs_t}")


if __name__ == "__main__":
    main()
