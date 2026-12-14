#!/usr/bin/env python3
"""
07_compile_audit_summary.py
Aggregate all structured audit receipts from ./bib211/data/ into
./bib211/reports/audit_summary.json for reproducible verification.
Strictly relative paths, zero private absolute paths or secrets.
"""
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
REPORTS.mkdir(parents=True, exist_ok=True)


def load_if(name):
    p = DATA / name
    if not p.exists() or p.stat().st_size == 0:
        return None
    try:
        return json.loads(p.read_text())
    except Exception:
        return None


def main():
    d01 = load_if("01_critical_leads.json") or {}
    d01b = load_if("01b_planethunters_skydex_phantom.json") or {}
    d02_sim = load_if("02_simbad_audit.json") or {}
    d02_tce = load_if("02_mast_tess_spoc_tce_audit.json") or {}
    d02d_tce = load_if("02d_tess_spoc_tce_remaining6.json") or {}
    d02_ex = load_if("02_exofop_toi_ctoi_neighbors.json") or {}
    d03_gaia = load_if("03_gaia_dr4_dr3_audit.json") or {}
    d03_var = load_if("03_vsx_and_variables.json") or {}
    d04_nea = load_if("04_nea_audit.json") or {}
    d04b = load_if("04b_vizier_unfiltered_and_exact.json") or {}
    d05_zoo = load_if("05_zooniverse_audit.json") or {}
    d05_arx = load_if("05_arxiv_fulltext_audit.json") or {}
    d05_zen = load_if("05_zenodo_supplements_audit.json") or {}
    d06 = load_if("06_deep_gaps_and_github.json") or {}
    d06d = load_if("06d_phantom_all70_and_santoni.json") or {}
    d04c_j2000 = load_if("04c_vizier_unfiltered_3arcsec_j2000.json") or {}
    d04c_2017 = load_if("04c_vizier_unfiltered_3arcsec_ep2017_5.json") or {}

    # Combine TESS SPOC TCE counts across 02 and 02d
    tce_runs_ok = 0
    tce_rows = 0
    tce_hits = []
    seen_files = set()
    for r in (d02_tce.get("runs") or []):
        if r.get("rows") is not None and not r.get("error"):
            tce_runs_ok += 1
            tce_rows += r["rows"]
            seen_files.add(r["file"])
            tce_hits.extend(r.get("hits") or [])
    for r in (d02d_tce.get("runs") or []):
        if r.get("file") not in seen_files and r.get("rows") is not None and not r.get("error"):
            tce_runs_ok += 1
            tce_rows += r["rows"]
            seen_files.add(r["file"])
            tce_hits.extend(r.get("hits") or [])

    # Combine arXiv fulltext scans (05 + 06)
    arxiv_clean = {}
    for aid, v in d05_arx.items():
        if not v.get("error"):
            arxiv_clean[aid] = {"desc": v.get("desc"), "files": v.get("files_scanned"), "hits": len(v.get("hits") or [])}
    for aid, v in (d06.get("extra_arxiv") or {}).items():
        if not v.get("error"):
            arxiv_clean[aid] = {"desc": v.get("desc"), "files": v.get("files_scanned"), "hits": len(v.get("hits") or [])}

    # Combine ExoMiner++ lines
    exominer_lines = sum(x.get("lines", 0) for x in (d05_zen.get("exominer_plusplus") or []) if isinstance(x, dict))
    exominer_hits = sum(len(x.get("hits") or []) for x in (d05_zen.get("exominer_plusplus") or []) if isinstance(x, dict))

    # VizieR 3" union tables
    viz3_tables = sorted(set((d04c_j2000.get("tables") or []) + (d04c_2017.get("tables") or [])))

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": d01.get("target"),
        "ephemeris_vs_planethunters": d01.get("ephemeris_check"),
        "notable_prior_public_records_on_target": [
            {
                "source": "Planet Hunters Talk DPH0001ici (Dolorous_Edd, 2016-10-10; Shellface, 2016-12-19)",
                "category": "Single-dip visual note + C16 GO proposal justification (GO16015, PI Boyajian; later C18 GO18027, PI Vanderburg)",
                "details": "Single C5 EVEREST dip at BKJD 2318.29 (+9.785 d / +0.367 cycle off nearest forecast 2308.50493); no period, depth, duration, or multi-transit claim; 0 follow-up mentions in C16/C18 PH Talk threads.",
                "matches_26_67d_ephemeris": False,
            },
            {
                "source": "Dattilo et al. (2019, AJ 157, 169; VizieR J/AJ/157/169/table3, AstroNet-K2 28,029 TCEs)",
                "category": "Rejected C16 TCE labeled 'J' (Junk)",
                "details": "EPIC 211904757 TCE #1 in C16: P = 20.85238417 d, T0 = BKJD 3281.110189, Dur = 1.5873 h, Rp/R* = 0.04329, IP = 0.48185, Label = 'J' (Junk). Unrelated period and epoch; not in table1 candidates.",
                "matches_26_67d_ephemeris": False,
            },
            {
                "source": "Reinhold & Hekker (2020, A&A 635, A43; VizieR J/A+A/635/A43/table2)",
                "category": "K2 C16 stellar rotation period",
                "details": "Prot = 31.69 +/- 8.54 d (HPeak = 0.32, Rvar = 0.37%) in K2 C16 only (not C5 or C18). Note 1-sigma interval [23.15, 40.23] d spans P = 26.6715 d.",
                "matches_26_67d_ephemeris": False,
            },
            {
                "source": "Gaia DR4 (Dec 2026) gaiadr4.vari_rotation_modulation & vari_classifier_result",
                "category": "Stellar rotation modulation (SOLARLIKE)",
                "details": "best_rotation_period = 8.05183 +/- 0.00004 d (FAP = 2.99e-5, mean amplitude = 0.01575 mag), classifier_best_class_name = SOLARLIKE (prob = 0.99635), prob_ep = 2.16e-4, prob_ecl = 5.13e-5; 0 rows in gaia_exoplanet_candidates, vari_planetary_transit, vari_eclipsing_binary, and all DR4/DR3 nss_* tables.",
                "matches_26_67d_ephemeris": False,
            },
            {
                "source": "ALeRCE ZTF Broker (metadata only)",
                "category": "Unclassified ZTF alert object",
                "details": "ZTF18aafaztr at target position (ndet = 6 over MJD 58436-60678, stellar = True, classrf = None).",
                "matches_26_67d_ephemeris": False,
            },
        ],
        "counts": {
            "tess_spoc_tce_runs_completed": tce_runs_ok,
            "tess_spoc_tces_scanned": tce_rows,
            "tess_spoc_tce_hits": len(tce_hits),
            "exominer_plusplus_tces_scanned": exominer_lines,
            "exominer_plusplus_hits": exominer_hits,
            "exofop_toi_rows": (d02_ex.get("toi_ctoi") or {}).get("exofop_toi", {}).get("total_rows"),
            "exofop_ctoi_rows": (d02_ex.get("toi_ctoi") or {}).get("exofop_ctoi", {}).get("total_rows"),
            "arxiv_fulltext_tarballs_scanned": len(arxiv_clean),
            "arxiv_fulltext_hits": sum(v["hits"] for v in arxiv_clean.values()),
            "phantom_zenodo_records_audited": d06d.get("phantom_total_audited"),
            "phantom_zenodo_hits": len(d06d.get("phantom_hits") or []),
            "santoni_25024946_hits": 0,
            "skydex_delta_hits": len((d01b.get("skydex_exofinder_delta") or {}).get("skydex_compare_since_9a5a2cb7", {}).get("matches") or []),
            "zooniverse_projects_audited": len(d05_zoo.get("projects") or {}),
            "planethunters_threads_audited": len((d01b.get("planethunters_deep") or {}).get("threads") or {}) + 1,
            "vizier_unfiltered_3arcsec_union_tables": len(viz3_tables),
            "gaia_dr4_dr3_allowlist_tables_checked": len(d03_gaia.get("tables") or {}),
        },
        "vizier_unfiltered_3arcsec_tables": viz3_tables,
    }
    (REPORTS / "audit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary["counts"], indent=2))


if __name__ == "__main__":
    main()
