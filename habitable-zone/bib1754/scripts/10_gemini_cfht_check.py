#!/usr/bin/env python3
"""Check Gemini Observatory Archive JSON metadata (MAROON-X / 'Alopeke / etc.),
CFHT/CADC CAOM2 metadata, and update Kopparapu HZ summary with all literature Teff values."""
import json
import os
import urllib.parse
import urllib.request

OUT = "./bib1754/receipts"
HEADERS = {"User-Agent": "bib1754-metadata-audit/1.0"}
RA = 265.59431
DEC = 57.447771


def fetch(url, dest, timeout=20):
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            body = r.read()
            status = r.status
        with open(dest, "wb") as f:
            f.write(body)
        return True, status, len(body)
    except Exception as e:
        return False, str(e), 0


def main():
    log = {}
    # 1. Gemini Observatory Archive JSON summary (metadata only: MAROON-X, 'Alopeke, etc.)
    gem_url = f"https://archive.gemini.edu/jsonsummary/ra={RA}/dec={DEC}/sr=0.02"
    log["gemini_archive"] = fetch(gem_url, f"{OUT}/gemini_archive_meta.json")

    # 2. CADC TAP using caom2.Plane + caom2.Observation with CONTAINS(POINT, position_bounds)
    cadc = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
    q_cadc = (
        "SELECT o.collection, o.instrument_name, o.target_name, o.proposal_id, o.proposal_pi, "
        "p.time_bounds_lower, p.time_bounds_upper, p.time_exposure, p.dataProductType, p.dataRelease "
        "FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        f"WHERE CONTAINS(POINT('ICRS', {RA}, {DEC}), p.position_bounds) = 1 "
        "AND o.collection IN ('CFHT', 'GEMINI', 'SUBARU', 'HST', 'JWST')"
    )
    cadc_url = cadc + "?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q_cadc})
    log["cadc_caom2"] = fetch(cadc_url, f"{OUT}/cadc_caom2.json", timeout=25)

    # 3. Check TNG/HARPS-N via DACE public REST? Or IA2 TNG quick cone with 15s timeout
    # Also check EXPRES/SOPHIE/HARPS-N/APF via VizieR catalogs if any exist
    viz_asu = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    for label, cat in [
        ("viz_apf_uc", "J/ApJS/210/5"),
        ("viz_howard22_flares", "J/MNRAS/512/L60"),
        ("viz_gan23", "J/AJ/165/17"),
        ("viz_guerrero21", "J/ApJS/254/39"),
    ]:
        url = viz_asu + "?" + urllib.parse.urlencode({"-source": cat, "-c": f"{RA} +{DEC}", "-c.rs": "10", "-out.max": "5"})
        log[label] = fetch(url, f"{OUT}/{label}.tsv", timeout=15)

    with open(f"{OUT}/10_fetch_log.json", "w") as f:
        json.dump(log, f, indent=2)
    for k, v in log.items():
        print(f"{k}: {v}")

    # Inspect Gemini & CADC immediately
    if log["gemini_archive"][0]:
        gd = json.load(open(f"{OUT}/gemini_archive_meta.json"))
        print(f"Gemini archive rows: {len(gd)}")
        from collections import Counter
        print("Gemini by (instrument, program_id, observation_type, object):",
              Counter((r.get("instrument"), r.get("program_id"), r.get("observation_type"), r.get("object")) for r in gd))
    if log["cadc_caom2"][0]:
        cd = json.load(open(f"{OUT}/cadc_caom2.json"))
        print(f"CADC CAOM2 rows: {len(cd.get('data', []))}")
        from collections import Counter
        print("CADC by (collection, instrument, target, proposal_id, pi):",
              Counter((r[0], r[1], r[2], r[3], r[4]) for r in cd.get("data", [])))


if __name__ == "__main__":
    main()
