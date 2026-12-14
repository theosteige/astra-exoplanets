import json

d = json.load(open("./bib560/raw/vizier_approved_data.json"))

# 1. Gaia DR3 closest 15 stars + any bright (G<16) or high-RUWE (>1.4) or NSS!=0 within 60"
print("=== GAIA DR3 CONE 60\" (closest 12 + G<16 or RUWE>1.4 or NSS>0) ===")
g = d["gaiadr3_cone60"]["rows"]
shown = set()
for i, r in enumerate(g):
    sep = float(r["_r"]) if r.get("_r") else 999
    gmag = float(r["Gmag"]) if r.get("Gmag") else 99
    ruwe = float(r["RUWE"]) if r.get("RUWE") else 0
    nss = int(r["NSS"]) if r.get("NSS") and r["NSS"].isdigit() else 0
    if i < 12 or gmag < 16.0 or ruwe > 1.4 or nss > 0 or r.get("Source") in ("2082162147537254400", "2082162147537267456", "2082162044458037504", "2082162147537267456", "2082162044458031872"):
        print(f"  r={sep:5.2f}\" Src={r['Source']} G={r['Gmag']:>6s} BP-RP={r['BP-RP']:>5s} Plx={r['Plx']:>6s}({r['e_Plx']:>5s}) pm=({r['pmRA']:>6s},{r['pmDE']:>6s}) RUWE={r['RUWE']:>5s} NSS={r['NSS']} Teff={r['Teff']}")

print("\n=== KIC CONE 60\" (closest 12 + Kp<16) ===")
for i, r in enumerate(d["kic_cone60"]["rows"]):
    kp = float(r["kepmag"]) if r.get("kepmag") else 99
    if i < 10 or kp < 16.0 or r.get("KIC") in ("8845205", "8845251", "8845221"):
        print(f"  r={r['_r']:>6s}\" KIC={r['KIC']} Kp={r['kepmag']} g={r['gmag']} r={r['rmag']} i={r['imag']} J={r['Jmag']} K={r['Kmag']}")

print("\n=== TIC82 KEY SOURCES (KIC 8845205, 8845251, 8845221, closest 5) ===")
for i, r in enumerate(d["tic82_cone60"]["rows"]):
    if i < 5 or r.get("TIC") in ("239275865", "239275856", "239275819"):
        print(" ", r)

# Print all other non-empty tables completely
for k, v in d.items():
    if k in ("gaiadr3_cone60", "kic_cone60", "tic82_cone60"):
        continue
    rows = v.get("rows", [])
    if rows:
        print(f"\n=== {k} ({v['source']}, {len(rows)} rows) ===")
        for r in rows:
            print(" ", r)
