import json

s1 = json.load(open("./bib560/raw/vizier_schema_summary.json"))
s2 = json.load(open("./bib560/raw/vizier_schema_summary_b2.json"))

print("=== BATCH 1 MIDDLE TABLES ===")
for c in ["J/ApJ/866/99", "J/ApJ/807/45", "J/ApJS/213/5", "J/AJ/153/71", "J/AJ/153/66", "J/AJ/155/161", "J/AJ/156/83", "J/AJ/152/8"]:
    for t in s1.get(c, []):
        print(f"{t['table']}: {t['cols']}")

print("\n=== BATCH 2 APPROVED STATIC/PERIOD-ONLY CANDIDATE TABLES ===")
skip_ttv = {"J/ApJS/234/9", "J/ApJ/807/170", "J/AJ/157/171", "J/other/RAA/19.41", "J/MNRAS/505/1293"}
for c, val in s2.items():
    if isinstance(val, list) and val:
        tag = "[SCHEMA-ONLY REJECTED TTV/TDV]" if c in skip_ttv else ""
        for t in val:
            if c in skip_ttv:
                print(f"{tag} {t['table']}: {t['desc']}")
            else:
                print(f"{t['table']}: {t['cols']}")
