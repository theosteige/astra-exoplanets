#!/usr/bin/env python3
"""Local synthesis & receipt consolidation script (zero network calls).
Verifies co-moving companion silence, computes static duration/period-ratio
consistency checks, and builds portable ./bib1492/receipts.json.
"""
import json
import math
import urllib.parse
from pathlib import Path

RAW_DIR = Path("./bib1492/raw")
OUT_DIR = Path("./bib1492")

# 1. Check Gaia DR3 180" co-moving companions
s2 = json.load(open(RAW_DIR / "step2_vizier_core.json"))
g_prim = next(iter(s2["data"]["gaiadr3_primary"]["tables"].values()))["rows"][0]
plx0 = float(g_prim["Plx"])
pmra0 = float(g_prim["pmRA"])
pmde0 = float(g_prim["pmDE"])
g0 = float(g_prim["Gmag"])
d_pc = 1000.0 / plx0
M_G = g0 - 5.0 * math.log10(d_pc / 10.0)
print(f"Primary Gaia DR3: Plx={plx0:.4f} mas (d={d_pc:.2f} pc), PM=({pmra0:.3f}, {pmde0:.3f}), G={g0:.4f}, M_G={M_G:.3f}")

comov_rows = next(iter(s2["data"]["gaiadr3_comoving_180arcsec"]["tables"].values()))["rows"]
close_pm = []
for r in comov_rows:
    if r["Source"] == g_prim["Source"]:
        continue
    try:
        pmra = float(r["pmRA"])
        pmde = float(r["pmDE"])
        plx = float(r["Plx"])
    except Exception:
        continue
    dpm = math.hypot(pmra - pmra0, pmde - pmde0)
    dplx = abs(plx - plx0)
    if dpm < 10.0 and dplx < 1.0:
        close_pm.append((r["_r"], r["Source"], plx, pmra, pmde, dpm, r["Gmag"]))
print(f"Co-moving candidates within 180\" (|dPlx|<1 mas, dPM<10 mas/yr): {len(close_pm)}")
for x in close_pm:
    print(" ", x)

# Also check nearest Gaia DR3 neighbor within 60"
cone_rows = next(iter(s2["data"]["gaiadr3_cone_60arcsec"]["tables"].values()))["rows"]
neighbors = [r for r in cone_rows if r["Source"] != g_prim["Source"]]
print(f"Gaia DR3 neighbors within 60\": {len(neighbors)}; nearest at {neighbors[0]['_r']}\" (G={neighbors[0]['Gmag']}, dG=+{float(neighbors[0]['Gmag'])-g0:.2f})")
bright_neighbors = [r for r in neighbors if r.get("Gmag") and float(r["Gmag"]) - g0 < 4.0]
print(f"Neighbors within 60\" with dG < 4.0 mag ({len(bright_neighbors)}):")
for r in bright_neighbors:
    print(f"  r={r['_r']}\" src={r['Source']} G={r['Gmag']} (dG=+{float(r['Gmag'])-g0:.2f}) Plx={r.get('Plx')} RUWE={r.get('RUWE')}")

# 2. Static transit duration & period-ratio context (strictly no confirmation claim)
P_cand = 120.15194166436
E_cand = 838.42617981
T_obs_h = 5.39
P_b = 16.75255
P_rot = 14.09  # Santos+21 (Mazeh+15: 14.15 d, Reinhold+13: 14.36 d)

G_cgs = 6.67430e-8
M_sun = 1.98847e33
R_sun = 6.957e10
AU_cm = 1.495978707e13

def t14_circ_central_hr(P_d, M_msun, R_rsun):
    P_s = P_d * 86400.0
    a_cm = (G_cgs * (M_msun * M_sun) * (P_s / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    a_rs = a_cm / (R_rsun * R_sun)
    T_s = (P_s / math.pi) / a_rs
    return T_s / 3600.0, a_cm / AU_cm, a_rs

for name, M, R in [
    ("Berger+20 GKSPC K dwarf", 0.671, 0.653),
    ("Petigura+22 CKS X K dwarf", 0.67, 0.66),
    ("Mathur+17 DR25 legacy subgiant", 0.955, 1.802),
]:
    t0_h, a_au, a_rs = t14_circ_central_hr(P_cand, M, R)
    ratio = T_obs_h / t0_h
    b_circ = math.sqrt(max(0.0, 1.0 - ratio ** 2)) if ratio <= 1.0 else float("nan")
    print(f"{name:32s}: a={a_au:.4f} AU, a/R*={a_rs:.1f}, T14(b=0)={t0_h:.2f} h, T_obs/T0={ratio:.3f}, implied_b_circ={b_circ:.2f}")

print(f"Period ratios: P_cand/P_b = {P_cand/P_b:.4f}; P_cand/P_rot(14.09) = {P_cand/P_rot:.4f}; P_cand/P_rot(14.15) = {P_cand/14.15:.4f}")

# 3. Consolidate all source receipts from step1..step6b
all_receipts = []
forbidden_domains = ("esa.int", "mast.stsci.edu", "exoplanetarchive.ipac.caltech.edu", "exofop.ipac.caltech.edu", "openalex.org", "arxiv.org", "scixplorer.org", "adsabs.harvard.edu")
for fname in [
    "step1_simbad.json",
    "step1b_simbad_refs.json",
    "step2_vizier_core.json",
    "step3_vizier_planets_ao_eb.json",
    "step4_crossref_zooniverse.json",
    "step5_vizier_details.json",
    "step6_meta_verify.json",
    "step6b_final_receipts.json",
]:
    obj = json.load(open(RAW_DIR / fname))
    for r in obj.get("receipts", []):
        u = r.get("url") or r.get("endpoint") or ""
        for fd in forbidden_domains:
            assert fd not in u.lower(), f"FORBIDDEN DOMAIN DETECTED: {u}"
        rec = dict(r)
        rec["raw_file"] = f"raw/{fname}"
        all_receipts.append(rec)

manifest = {
    "target": {
        "kepler": "Kepler-1492",
        "koi": "KOI-3412",
        "kic": 5780930,
        "tic": 121660826,
        "gaia_dr3": "2102111102390564864",
        "twomass": "2MASS J19142330+4102111",
        "simbad_host_oid": 8989910,
        "simbad_planet_b_oid": 10118715,
    },
    "policy_compliance": {
        "kepler_only_static_metadata": True,
        "forbidden_domains_accessed": 0,
        "time_series_or_pixels_accessed": False,
        "transit_lists_or_ttv_numerical_accessed": False,
        "rv_measurements_accessed": False,
        "tess_or_observing_calendars_accessed": False,
        "confirmation_claim": False,
    },
    "total_requests": len(all_receipts),
    "hosts_contacted": sorted({
        urllib.parse.urlparse(r.get("url") or r.get("endpoint") or "").hostname
        for r in all_receipts
    }),
    "receipts": all_receipts,
}
(OUT_DIR / "receipts.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
print(f"\nConsolidated {len(all_receipts)} receipts into ./bib1492/receipts.json")
print("Hosts contacted:", manifest["hosts_contacted"])
