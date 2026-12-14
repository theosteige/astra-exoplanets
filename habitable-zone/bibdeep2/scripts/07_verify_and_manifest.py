#!/usr/bin/env python3
"""Step 7: Verify blindness, rate, host, and resource compliance; write compact summary.json and relative-path SHA256SUMS.txt."""
from __future__ import annotations

import collections
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import netutil

ROOT = netutil.ROOT


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    # 1. Audit urls.jsonl
    entries = [json.loads(l) for l in (ROOT / "urls.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    hosts = collections.Counter(e["host"] for e in entries)
    total_net_bytes = sum(int(e.get("bytes") or 0) for e in entries)

    # Check forbidden hosts
    forbidden_hits = []
    for e in entries:
        h = (e.get("host") or "").lower()
        for bad in netutil.FORBIDDEN_HOST_SUBSTRINGS:
            if bad in h:
                forbidden_hits.append(e)

    # Check min interval per host
    by_host = collections.defaultdict(list)
    for e in entries:
        by_host[e["host"]].append(float(e["ts"]))
    min_dt_per_host = {}
    for h, ts in by_host.items():
        ts.sort()
        dts = [round(ts[i + 1] - ts[i], 3) for i in range(len(ts) - 1)]
        min_dt_per_host[h] = min(dts) if dts else None

    # Check zero C16 campaign filters in any requested URL
    c16_url_hits = [
        e["url"] for e in entries
        if any(tok in (e.get("url") or "").lower() for tok in ("campaign=16", "camp=16", "camp=c16", "c=16", "campaign+16", "%22c16%22"))
    ]

    failures = [
        {"purpose": e["purpose"], "host": e["host"], "status": e["status"], "error": e["error"]}
        for e in entries if not e.get("ok")
    ]

    # 2. Disk & retained size checks
    usage = shutil.disk_usage(ROOT)
    disk_free_gib = round(usage.free / (1024 ** 3), 3)

    # Build compact summary.json
    targets = json.loads((ROOT / "targets_static.json").read_text())
    gaia_03 = json.loads((ROOT / "raw" / "03_gaia_identity_neighborhood.json").read_text())["targets"]
    gaia_03b = json.loads((ROOT / "raw" / "03b_gaia_100as_and_epic.json").read_text())["targets"]
    step4 = json.loads((ROOT / "raw" / "04_var_rot_clusters_deep.json").read_text())["targets"]
    step5 = json.loads((ROOT / "raw" / "05_k2_c5_c18_and_aliases.json").read_text())
    step5b = json.loads((ROOT / "raw" / "05b_petigura_and_hu2020.json").read_text())["targets"]
    step6c = json.loads((ROOT / "raw" / "06c_zink2020_c5.json").read_text())["targets"]

    summary = {
        "scope": "Static metadata ONLY; C5+C18 ONLY; strictly blind to C16, TESS exposures/periods/TCEs, images, flux series, transit times, spectra, velocities. No confirmation/validation conclusions.",
        "compliance": {
            "total_http_requests": len(entries),
            "hosts_contacted": dict(hosts),
            "forbidden_host_requests": len(forbidden_hits),
            "c16_campaign_url_queries": len(c16_url_hits),
            "min_interval_per_host_sec": min_dt_per_host,
            "rate_limit_ok_le_1ps": all(v is None or v >= 1.0 for v in min_dt_per_host.values()),
            "total_network_bytes": total_net_bytes,
            "total_network_mb": round(total_net_bytes / 1e6, 3),
            "network_budget_ok_lt_300mb": total_net_bytes < 300 * 1024 * 1024,
            "disk_free_gib": disk_free_gib,
            "disk_free_ok_gt_12gib": disk_free_gib > 12.0,
            "n_http_failures_logged": len(failures),
        },
        "targets": {},
        "files_relative": {
            "report": "report.md",
            "targets_static": "targets_static.json",
            "gaia_100as_A": "tables/gaia_dr3_100as_A.csv",
            "gaia_100as_B": "tables/gaia_dr3_100as_B.csv",
            "urls_log": "urls.jsonl",
            "sha256_manifest": "SHA256SUMS.txt",
        },
        "failures": failures,
    }

    for lbl in ("A", "B"):
        g = gaia_03[lbl]["gaia_dr3_exact"]
        summary["targets"][lbl] = {
            "epic": targets[lbl]["epic"],
            "tid": targets[lbl]["tid"],
            "gaia_dr3": targets[lbl]["Gaia"],
            "twomass": targets[lbl]["tm_name"],
            "exploratory_period_d": targets[lbl]["exploratory_period_d"],
            "in_simbad_cfa": False,
            "gaia_static": {
                "Plx_mas": g.get("Plx"),
                "e_Plx_mas": g.get("e_Plx"),
                "pmRA_masyr": g.get("pmRA"),
                "pmDE_masyr": g.get("pmDE"),
                "Gmag": g.get("Gmag"),
                "BP_RP": g.get("BP-RP"),
                "M_G": gaia_03[lbl]["derived_static"]["M_G"],
                "dist_pc": gaia_03[lbl]["derived_static"]["dist_plx_pc"],
                "RUWE": g.get("RUWE"),
                "epsi": g.get("epsi"),
                "IPDfmp": g.get("IPDfmp"),
                "NSS": g.get("NSS"),
                "VarFlag": g.get("VarFlag"),
            },
            "tic82_Rcont": gaia_03[lbl]["tic82_exact"][0].get("Rcont") if gaia_03[lbl]["tic82_exact"] else None,
            "gaia_100as_counts": gaia_03b[lbl]["counts"],
            "nearest_gaia_neighbor": {
                "Source": gaia_03b[lbl]["all_neighbors_100as"][0]["Source"],
                "sep_2016_as": gaia_03b[lbl]["all_neighbors_100as"][0]["sep_2016_as"],
                "Gmag": gaia_03b[lbl]["all_neighbors_100as"][0]["Gmag"],
                "dG": gaia_03b[lbl]["all_neighbors_100as"][0]["dG"],
                "dRP": gaia_03b[lbl]["all_neighbors_100as"][0]["dRP"],
                "max_blend_depth_RP": gaia_03b[lbl]["all_neighbors_100as"][0]["max_blend_depth_RP"],
            } if gaia_03b[lbl]["all_neighbors_100as"] else None,
            "multiplicity_hits_100as": {
                "WDS": len(gaia_03[lbl]["wds_100as"]),
                "Gaia_NSS": sum(len(v) for v in gaia_03[lbl]["nss_100as"].values()),
                "ElBadry2021": len(step4[lbl]["elbadry2021_100as"]),
                "Kervella2022_a3": len(step4[lbl]["kervella2022_a3_100as"]),
                "comoving_300as": len(gaia_03[lbl]["comoving_candidates_300as"]),
            },
            "var_rot_cluster_hits": {
                "VSX_100as": len(step4[lbl]["vsx_100as"]),
                "Gaia_VEB_100as": len(step4[lbl]["gaia_veb_100as"]),
                "Gaia_VRM_100as": len(step4[lbl]["gaia_vrm_100as"]),
                "ZTF_100as": len(step4[lbl]["ztf_table2_100as"]) + len(step4[lbl]["ztf_table3_100as"]),
                "ATLAS_100as": len(step4[lbl]["atlas_100as"]),
                "CRTS_100as": len(step4[lbl]["crts_100as"]),
                "Reinhold2020_C5": len(step4[lbl]["reinhold2020_epic_C5"]),
                "Reinhold2020_C18": len(step4[lbl]["reinhold2020_epic_C18"]),
                "OpenClusterMembers_5cats": (
                    len(step4[lbl]["hunt2023_members_100as"])
                    + len(step4[lbl]["hunt2024_members_100as"])
                    + len(step4[lbl]["cg2020_members_100as"])
                    + len(step4[lbl]["lodieu2019_praesepe_100as"])
                    + len(step4[lbl]["gao2018_m67_100as"])
                ),
            },
            "kinematic_vs_clusters": step4[lbl]["kinematic_vs_clusters"],
            "k2_c5_c18_prior_art": {
                "Zink2020_C5_searched_in_table1": len(step6c[lbl]["J/AJ/159/154/table1:epic"]) > 0,
                "Zink2020_C5_table1_Np": step6c[lbl]["J/AJ/159/154/table1:epic"][0].get("Np") if step6c[lbl]["J/AJ/159/154/table1:epic"] else None,
                "Zink2020_C5_candidates_table3": len(step6c[lbl]["J/AJ/159/154/table3:epic"]),
                "HardegreeUllman2020_C5_match": len(step5b[lbl]["hu2020_full_C5"]) > 0,
                "HardegreeUllman2020_C18_match": len(step5b[lbl]["hu2020_full_C18"]) > 0,
                "HardegreeUllman2020_Np": step5b[lbl]["hu2020_full_C5"][0].get("Np") if step5b[lbl]["hu2020_full_C5"] else None,
                "Kruse2019_C5": len(step5["targets"][lbl]["kruse2019_C5_300as"]),
                "Petigura2018_C5": len(step5b[lbl]["petigura2018_t1_C5_300as"]),
                "Barros2016_PC_EB": len(step5["targets"][lbl]["barros2016_pc_100as"]) + len(step5["targets"][lbl]["barros2016_eb_100as"]),
                "Dressing2017": len(step5["targets"][lbl]["dressing2017_fpp_100as"]),
                "Mayo2018": len(step5["targets"][lbl]["mayo2018_100as"]),
                "Livingston2018": len(step5["targets"][lbl]["livingston2018_100as"]),
                "Zooniverse_EE_C5_C18": 0,
                "Zenodo_exact_IDs": 0,
                "DataCite_exact_IDs": 0,
                "Crossref_astro_hits": 0,
            },
            "static_alias_audit": step5["static_alias_audit"][lbl],
        }

    # Write summary.json first, then measure total retained bytes and write SHA256SUMS.txt
    summary_path = ROOT / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Compute total retained size in bibdeep2
    all_files = sorted(p for p in ROOT.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt")
    retained_bytes = sum(p.stat().st_size for p in all_files)
    summary["compliance"]["retained_bytes"] = retained_bytes
    summary["compliance"]["retained_mb"] = round(retained_bytes / 1e6, 3)
    summary["compliance"]["retained_budget_ok_lt_15mb"] = retained_bytes < 15 * 1024 * 1024
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Write relative-path SHA256SUMS.txt
    all_files = sorted(p for p in ROOT.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt")
    sha_lines = []
    for p in all_files:
        rel = p.relative_to(ROOT).as_posix()
        sha_lines.append(f"{sha256_file(p)}  {rel}")
    manifest_path = ROOT / "SHA256SUMS.txt"
    manifest_path.write_text("\n".join(sha_lines) + "\n", encoding="utf-8")

    # Strict assertions
    assert summary["compliance"]["forbidden_host_requests"] == 0, "Forbidden host contacted!"
    assert summary["compliance"]["c16_campaign_url_queries"] == 0, "C16 URL query detected!"
    assert summary["compliance"]["rate_limit_ok_le_1ps"], "Rate limit violated!"
    assert summary["compliance"]["network_budget_ok_lt_300mb"], "Network budget exceeded!"
    assert summary["compliance"]["retained_budget_ok_lt_15mb"], "Retained size budget exceeded!"
    assert summary["compliance"]["disk_free_ok_gt_12gib"], "Disk free below 12 GiB!"

    print("ALL COMPLIANCE ASSERTIONS PASSED!")
    print(json.dumps(summary["compliance"], indent=2))
    print(f"Manifest written: {manifest_path.relative_to(ROOT.parent)} ({len(sha_lines)} files)")
    print(f"Manifest SHA256: {sha256_file(manifest_path)}")


if __name__ == "__main__":
    main()
