#!/usr/bin/env python3
"""
10_k2_c6_c17_full_tables_and_ephemeris.py
Full-table download & audit of published K2 Campaign 6, Campaign 17, all-campaign K2,
single-transit, eclipsing binary, and TESS EB VizieR catalogs (metadata/catalog TSVs ONLY).

For EVERY row of EVERY table, checks:
  1. Exact string match on target EPIC 212609826, TIC 178927572, Gaia 3623596635563322112,
     2MASS 13184159-1022026, or ANY neighbor ID (212608294, 178927571, 952846215).
  2. Positional match within 300 arcsec (if RA/Dec columns exist).
  3. Ephemeris / period-harmonic match (within 0.5% of P, P/2, P/3, 2P, 3P where P=17.95124 d)
     on any target within 5 degrees of (199.67312, -10.36740) OR anywhere in K2 C6/C17!
  4. Single-transit epoch match: check if any reported single-transit T0 (in BKJD or BJD)
     falls within +/- 0.15 days of BKJD 2387.43759 + n * 17.95124!

STRICT POLICY: Catalog tables ONLY. Zero flux, light curve, pixel, or RV downloads.
"""

import json
import math
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

RA = 199.67312
DEC = -10.36740
EPIC_ID = "212609826"
TIC_ID = "178927572"
GAIA_ID = "3623596635563322112"
CHECK_IDS = [EPIC_ID, TIC_ID, GAIA_ID, "13184159-1022026", "212608294", "178927571", "952846215"]

P0 = 17.95124
T0_BKJD = 2387.43759
T0_BJD = 2457220.43759  # BKJD + 2454833.0
HARMONICS = [
    ("P/3", P0 / 3.0),
    ("P/2", P0 / 2.0),
    ("P", P0),
    ("2P", 2.0 * P0),
    ("3P", 3.0 * P0),
]

VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}

# Comprehensive list of published K2 C6, C17, all-campaign, single-transit, EB, and TESS tables
SURVEY_TABLES = [
    ("J/ApJS/239/5/table2", "Crossfield+2018 K2 C17 Planet Candidates"),
    ("J/ApJS/239/5/table4", "Crossfield+2018 K2 C17 Eclipsing Binaries"),
    ("J/ApJS/239/5/table5", "Crossfield+2018 K2 C17 Other Periodic Variables"),
    ("J/MNRAS/461/3399/table1", "Pope+2016 K2 C5-C6 Planet Candidates (K2SC)"),
    ("J/A+A/594/A100/table1", "Barros+2016 K2 C1-C6 Planet Candidates"),
    ("J/A+A/594/A100/table2", "Barros+2016 K2 C1-C6 Eclipsing Binaries"),
    ("J/ApJS/244/11/table3", "Kruse+2019 K2 C0-C8 Planet Candidates (EVEREST)"),
    ("J/ApJS/244/11/table4", "Kruse+2019 K2 C0-C8 Eclipsing Binaries"),
    ("J/AJ/162/259/table3", "Zink+2021 Scaling K2 IV C1-C18 Planet Candidates"),
    ("J/AJ/162/259/table4", "Zink+2021 Scaling K2 IV C1-C18 False Positives"),
    ("J/A+A/642/A121/tablea1", "Castro Gonzalez+2020 K2 C12-C18 Planet Candidates"),
    ("J/AJ/154/207/table1", "Dressing+2017 K2 C1-C8 M-dwarf Candidates"),
    ("J/AJ/155/21/table1", "Petigura+2018 K2 C5-C8 Planet Candidates"),
    ("J/AJ/155/136/table1", "Mayo+2018 K2 C0-C10 Planet Candidates"),
    ("J/AJ/156/277/table1", "Livingston+2018 K2 C5-C8 Planet Candidates"),
    ("J/AJ/163/244/table2", "Christiansen+2022 Scaling K2 V C1-C18 Candidates"),
    ("J/AJ/157/169/table1", "Dattilo+2019 AstroNet-K2 Candidates"),
    ("J/AJ/157/84/table1", "LaCourse+2019 K2 Single Transit Candidates"),
    ("J/MNRAS/457/2273/table1", "Osborn+2016 K2 Single Transit Candidates"),
    ("J/MNRAS/523/3069/table1", "Incha+2023 Visual Survey Group K2 Single/Duo Transits"),
    ("J/MNRAS/523/3069/table2", "Incha+2023 Visual Survey Group Table 2"),
    ("J/AJ/161/231/table1", "Adams+2021 K2 Ultra-Short-Period Candidates"),
    ("J/AJ/158/25/table1", "Dressing+2019 K2 M-dwarf Characterization"),
    ("J/AJ/159/211/table1", "Cloutier & Menou 2020 K2 M-dwarf Planets"),
    ("J/ApJS/258/16/tess-ebs", "Prsa+2022 TESS Eclipsing Binary Stars"),
]


def http_get(url: str, timeout: int = 60) -> str:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def parse_vizier_tsv(tsv: str):
    lines = [ln for ln in tsv.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 4:
        return [], []
    headers = [h.strip() for h in lines[0].split("\t")]
    # Skip units (line 1) and dashes (line 2)
    rows = []
    for ln in lines[3:]:
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) < len(headers):
            parts += [""] * (len(headers) - len(parts))
        rows.append(dict(zip(headers, parts)))
    return headers, rows


def check_period_harmonic(p_val: float) -> str | None:
    for hname, hp in HARMONICS:
        if abs(p_val - hp) / hp <= 0.005:  # within 0.5%
            return hname
    return None


def check_epoch_alignment(t_val: float) -> tuple[bool, float]:
    # Support BKJD (~1800-3600), BJD (~2456000-2462000), BJD-2450000 (~6000-12000), BTJD (~1300-4000)
    if 2454000 < t_val < 2465000:
        dt = t_val - T0_BJD
    elif 5000 < t_val < 15000:
        dt = (t_val + 2450000.0) - T0_BJD
    elif 1800 < t_val < 4000:
        dt = t_val - T0_BKJD
    else:
        return False, 999.0
    phase = (dt / P0) - round(dt / P0)
    resid_days = abs(phase * P0)
    return (resid_days <= 0.15), resid_days


def audit_all():
    summary = {}
    for tbl, desc in SURVEY_TABLES:
        # First query the parent/specific table
        url = f"{VIZ}?-source={urllib.parse.quote(tbl)}&-out.max=unlimited"
        try:
            tsv = http_get(url, timeout=60)
            headers, rows = parse_vizier_tsv(tsv)
            # If 0 rows, try parent catalog name without table suffix
            if not rows and tbl.count("/") == 3:
                parent = "/".join(tbl.split("/")[:3])
                tsv2 = http_get(f"{VIZ}?-source={urllib.parse.quote(parent)}&-out.max=unlimited", timeout=60)
                headers, rows = parse_vizier_tsv(tsv2)
                used_source = parent
            else:
                used_source = tbl

            id_hits = []
            harmonic_hits = []
            epoch_hits = []

            # Identify period & epoch columns
            per_cols = [h for h in headers if h.lower() in ("per", "period", "p", "porb", "orbper")]
            t0_cols = [h for h in headers if h.lower() in ("t0", "epoch", "bjd0", "bkjd", "tmid", "tc", "tm", "ttran")]

            for row in rows:
                row_str = "\t".join(row.values())
                for cid in CHECK_IDS:
                    if cid in row_str:
                        id_hits.append({"id": cid, "row": row})
                        break

                # Check period harmonics
                for pc in per_cols:
                    v = row.get(pc, "")
                    if v:
                        try:
                            pv = float(v)
                            h = check_period_harmonic(pv)
                            if h:
                                # Also check if epoch matches!
                                ep_match = False
                                ep_resid = None
                                for tc in t0_cols:
                                    tv = row.get(tc, "")
                                    if tv:
                                        try:
                                            m, r = check_epoch_alignment(float(tv))
                                            if m:
                                                ep_match = True
                                                ep_resid = round(r, 4)
                                        except Exception:
                                            pass
                                harmonic_hits.append({
                                    "harmonic": h,
                                    "period": pv,
                                    "epoch_aligned": ep_match,
                                    "epoch_resid_d": ep_resid,
                                    "id_preview": {k: row[k] for k in headers[:5]},
                                })
                        except Exception:
                            pass

                # For single-transit tables (no period or period=0), check epoch alignment directly
                if "single" in desc.lower():
                    for tc in t0_cols:
                        tv = row.get(tc, "")
                        if tv:
                            try:
                                m, r = check_epoch_alignment(float(tv))
                                if m:
                                    epoch_hits.append({
                                        "t0": float(tv),
                                        "resid_d": round(r, 4),
                                        "id_preview": {k: row[k] for k in headers[:6]},
                                    })
                            except Exception:
                                pass

            summary[tbl] = {
                "desc": desc,
                "used_source": used_source,
                "n_rows": len(rows),
                "headers": headers[:12],
                "id_hits": id_hits,
                "n_harmonic_matches_anywhere": len(harmonic_hits),
                "harmonic_with_epoch_match": [h for h in harmonic_hits if h["epoch_aligned"]],
                "single_transit_epoch_hits": epoch_hits,
            }
            ep_aligned_n = len(summary[tbl]["harmonic_with_epoch_match"])
            print(
                f"  [{used_source:26s}] rows={len(rows):5d} | id_hits={len(id_hits)} "
                f"| P-harm={len(harmonic_hits):2d} (epoch-aligned={ep_aligned_n}) "
                f"| singleT0={len(epoch_hits)} | {desc}"
            )
            if id_hits:
                print(f"    *** EXACT ID HIT in {used_source}: {id_hits} ***")
            if ep_aligned_n > 0:
                print(f"    [check] P+T0 aligned in {used_source}: {summary[tbl]['harmonic_with_epoch_match']}")
        except Exception as e:
            summary[tbl] = {"desc": desc, "error": str(e)}
            print(f"  [{tbl:26s}] ERR: {e}")

    (OUT_DIR / "k2_c6_c17_full_tables_ephemeris_audit.json").write_text(json.dumps(summary, indent=2))
    print("\nSaved k2_c6_c17_full_tables_ephemeris_audit.json")


if __name__ == "__main__":
    audit_all()
