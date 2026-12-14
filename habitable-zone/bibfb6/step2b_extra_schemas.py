#!/usr/bin/env python3
"""Step 2b: Schema check additional SIMBAD-discovered Kepler M-dwarf/multiplicity/flare catalogs."""
import json
import urllib.parse
from audit_client import AuditClient
from step2_vizier_schemas import VIZIER_VOTABLE, parse_votable_schemas

EXTRA_CATS = [
    "J/AJ/159/139",      # Lamman+2020 Robo-AO M-dwarf multiplicity survey
    "J/ApJS/241/29",     # Yang & Liu 2019 Kepler flare catalog
    "J/ApJ/849/36",      # Yang+2017 M-dwarf flaring
    "J/AJ/162/98",       # Boyle+2021 Seeking echoes of circumstellar disks
    "J/MNRAS/457/2877",  # Gaidos+2016 Kepler M-dwarf properties
    "J/ApJ/807/45",      # Dressing & Charbonneau 2015
    "J/A+A/583/A65",     # Reinhold & Gizon 2015 differential rotation
    "J/ApJ/892/31",      # Birky+2020 APOGEE M dwarfs
    "J/ApJ/952/131",     # Mathur+2023 S_ph magnetic activity
    "J/A+A/649/A6",      # Gaia EDR3 GCNS
    "J/AJ/158/75",       # Hardegree-Ullman+2019 mid-M Kepler occurrence
    "J/ApJS/276/47",     # Gan+2025 Metallicity dependence of giant planets around M dwarfs
    "J/ApJ/866/99",      # retry check? skip - already 0
    "J/AJ/156/264",      # Berger+2018? wait check
]


def main():
    client = AuditClient()
    with open("bibfb6/parsed/vizier_schemas.json") as f:
        all_schemas = json.load(f)

    for cat in EXTRA_CATS:
        if cat == "J/ApJ/866/99":
            continue
        q = urllib.parse.urlencode({"-source": cat, "-out.max": "0", "-out.all": "1"})
        url = f"{VIZIER_VOTABLE}?{q}"
        safe_cat = cat.replace("/", "_")
        payload, rec = client.fetch(
            url,
            label=f"vizier_schema_{safe_cat}",
            save_relpath=f"bibfb6/raw/schemas/{safe_cat}.xml",
        )
        if payload is None:
            print(f"[WARN] {cat}: {rec.get('status')}")
            continue
        parsed = parse_votable_schemas(payload)
        if not parsed:
            print(f"[MISS] {cat}: 0 tables")
        else:
            for tname, tinfo in parsed.items():
                all_schemas[tname] = tinfo
                fnames = [f["name"] for f in tinfo["fields"]]
                print(f"[OK] {tname} ({len(fnames)} cols): {fnames}")

    with open("bibfb6/parsed/vizier_schemas.json", "w") as f:
        json.dump(all_schemas, f, indent=2)
    print(f"Total VizieR schemas now: {len(all_schemas)}")


if __name__ == "__main__":
    main()
