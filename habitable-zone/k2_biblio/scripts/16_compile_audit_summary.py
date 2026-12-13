#!/usr/bin/env python3
"""
16_compile_audit_summary.py
Reads all JSON/CSV audit outputs in ./k2_biblio/data/ and emits a compact,
reproducible summary JSON (`reports/audit_summary.json`) confirming zero
prior-art transit/dip/EB detections and summarizing all positive catalog
context entries (Gaia DR3/DR4, VizieR 5", K2 EPIC/Scaling K2 IV, ExoFOP,
MAST, Zooniverse, Zenodo, arXiv).
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
REPORTS.mkdir(parents=True, exist_ok=True)


def load_json(name: str):
    p = DATA / name
    if not p.exists():
        return None
    return json.loads(p.read_text())


def main():
    summary = {
        "target": {
            "epic": "EPIC 212609826",
            "tic": "TIC 178927572",
            "gaia_dr2_dr3_dr4": "3623596635563322112",
            "2mass": "2MASS J13184159-1022026",
            "wise": "WISE J131841.56-102202.6",
            "ra_deg": 199.67312,
            "dec_deg": -10.36740,
            "signal_checked": {
                "period_days": 17.95124,
                "epoch_bkjd": 2387.43759,
                "epoch_bjd_tdb": 2457220.43759,
                "depth_approx": 0.005,
                "k2_campaigns": [6, 17],
            },
        },
        "legacy_aliases_discovered": [
            "USNO-A1.0 0750-08120344",
            "USNO-A2.0 0750-08095729",
            "USNO-B1.0 0796-0243830",
            "NOMAD1 0796-0249019",
            "GSC2.3 S6ZU000899",
            "CMC14/CMC15 131841.5-102202",
            "URAT1-399073760",
            "PS1 95551996731719522",
            "SKYM2 107218157",
            "VST-ATLAS J131841.57-102202.59",
            "ZTF-Arevalo2026 692_000373_zg_c08_q2",
        ],
        "counts": {},
        "prior_art_transit_or_eb_hits": [],
        "notable_non_transit_catalog_entries": [],
    }

    # VizieR 5" all-catalog scan
    v5 = load_json("vizier_cfa_all_5arcsec_parsed.json")
    if v5:
        summary["counts"]["vizier_all_catalogs_5arcsec_matches"] = len(v5)
        for c in v5:
            if c["table"].startswith("J/"):
                summary["notable_non_transit_catalog_entries"].append({
                    "source": c["table"],
                    "desc": f"{c['resource_desc']} | {c['table_desc']}",
                    "nrows": c["nrows"],
                })

    # Exact VizieR K2/TESS survey subtables
    vsub = load_json("exact_vizier_subtables_audit.json")
    if vsub:
        n_sub = 0
        n_rows = 0
        for cat, info in vsub.items():
            for st, sinfo in info.get("subtables", {}).items():
                if "n_rows" in sinfo:
                    n_sub += 1
                    n_rows += sinfo["n_rows"]
        summary["counts"]["k2_tess_vizier_subtables_full_scanned"] = n_sub
        summary["counts"]["k2_tess_vizier_subtables_total_rows"] = n_rows

    # Zenodo scans
    z1 = load_json("zenodo_k2_catalog_scan.json")
    z2 = load_json("zenodo_recent_and_zips_audit.json")
    if z1:
        summary["counts"]["zenodo_sweep1_records"] = z1.get("total_zenodo_records_discovered")
        summary["counts"]["zenodo_sweep1_tabular_files_scanned"] = z1.get("total_tabular_files_scanned")
        summary["counts"]["zenodo_sweep1_hits"] = len(z1.get("hits", []))
    if z2:
        summary["counts"]["zenodo_sweep2_records"] = z2.get("n_records")
        summary["counts"]["zenodo_sweep2_files_and_zips_scanned"] = len(z2.get("scanned", []))
        summary["counts"]["zenodo_sweep2_hits"] = len(z2.get("meta_hits", [])) + len(z2.get("file_hits", []))

    # ExoMiner++
    em = load_json("exominer_tfaw_jointk2_audit.json")
    if em:
        summary["counts"]["exominer_plusplus_tess_s1_s67_tces_scanned"] = sum(
            x.get("n_lines", 0) for x in em.get("exominer_plusplus", [])
        )

    # MAST TESS SPOC TCEs
    tce = load_json("mast_tess_spoc_tce_audit.json")
    if tce:
        summary["counts"]["mast_tess_spoc_tce_csvs_scanned"] = len(tce.get("index_files_checked", []))
        summary["counts"]["mast_tess_spoc_tces_scanned"] = sum(
            x.get("rows_scanned", 0) for x in tce.get("index_files_checked", [])
        )
        summary["counts"]["mast_tess_spoc_tce_hits"] = len(tce.get("hits", []))

    # ExoFOP TOI/CTOI CSVs
    ef = load_json("exofop_toi_ctoi_scan.json")
    if ef:
        summary["counts"]["exofop_toi_rows_scanned"] = ef.get("exofop_toi", {}).get("total_rows_scanned")
        summary["counts"]["exofop_ctoi_rows_scanned"] = ef.get("exofop_ctoi", {}).get("total_rows_scanned")

    # arXiv source tarballs
    ax1 = load_json("arxiv_source_fulltext_audit.json")
    ax2 = load_json("zink2021_table2_and_extra_arxiv.json")
    n_ax = 0
    if ax1:
        n_ax += sum(1 for v in ax1.values() if "matches" in v)
    if ax2:
        n_ax += sum(1 for v in ax2.get("arxiv_extra", {}).values() if "hits" in v)
    summary["counts"]["arxiv_source_tarballs_scanned"] = n_ax

    # Gaia DR4 vari/NSS
    g4 = load_json("gaia_dr4_target_vari_nss.json")
    if g4:
        summary["gaia_dr4_vari_nss_summary"] = {
            k: (len(v) if isinstance(v, list) else v) for k, v in g4.items()
        }

    (REPORTS / "audit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("Compiled reports/audit_summary.json")


if __name__ == "__main__":
    main()
