import json
s = json.load(open("./bib560/raw/vizier_schema_summary.json"))
for cat, val in s.items():
    if isinstance(val, list):
        for t in val:
            print(f"{t['table']}: {t['cols']}")
    else:
        print(f"NONLIST {cat}: {val}")
