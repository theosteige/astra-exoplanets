"""Generate hash-verified manifest and combined summary table for ./fpp211 products."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

from k2_inputs import INPUT_MANIFEST, verify_and_read


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    scratch = Path(__file__).resolve().parent
    root = scratch.parent

    # 1. Re-verify all local read-only K2 input files
    verified_inputs = {}
    for key in INPUT_MANIFEST:
        p, _, digest, rel = verify_and_read(root, key)
        verified_inputs[key] = {"path": rel, "sha256": digest, "bytes": p.stat().st_size}

    # Also hash static catalog reference files
    ref_files = [
        "refs/fields/211904757/tic.csv",
        "refs/fields/211904757/gaia.csv",
        "refs/fields/211904757/twomass.csv",
        "refs/fields/211904757/wise.csv",
        "refs/gaia_fields/211904757/sources.csv",
        "refs/gaia_fields/211904757/environment.csv",
        "refs/records/175264879/exofop.json",
    ]
    for rel in ref_files:
        p = root / rel
        if p.exists():
            verified_inputs[f"ref_{p.parent.name}_{p.name}"] = {
                "path": rel,
                "sha256": sha256_file(p),
                "bytes": p.stat().st_size,
            }

    # 2. Combine Suite A baseline + Suite B Group 1 + Group 2 summary CSVs
    sa = json.loads((scratch / "suite_a_mc_summary.json").read_text())
    b1 = pd.read_csv(scratch / "suite_b1_summary.csv")
    b2 = pd.read_csv(scratch / "suite_b2_summary.csv")

    bl = sa["blocks"]["mc_200k_x15"]
    bp = bl["pooled"]
    lm = sa["lc_meta"]
    base_row = pd.DataFrame([{
        "config": "baseline_fcor_c5+16+18_3M",
        "category": "baseline",
        "lc_label": lm["label"],
        "n_points": lm["n_points"],
        "sigma_ppm": lm["sigma_white_ppm"],
        "N_per_seed": bl["N_per_seed"],
        "N_eff_pooled": bl["N_eff_pooled"],
        "n_nearby_active": 0,
        "nearby_active_ids": "",
        "pooled_FPP": bl["jackknife"]["pooled_FPP"],
        "jk_se_FPP": bl["jackknife"]["jackknife_se_FPP"],
        "seed_FPP_mean": bl["seed_FPP_mean"],
        "seed_FPP_sd": bl["seed_FPP_sd"],
        "seed_FPP_min": bl["seed_FPP_min"],
        "seed_FPP_max": bl["seed_FPP_max"],
        "pooled_NFPP": bl["jackknife"]["pooled_NFPP"],
        "jk_se_NFPP": bl["jackknife"]["jackknife_se_NFPP"],
        "seed_NFPP_mean": 0.0,
        "pooled_TP": bp["P_TP"],
        "pooled_PTP": bp["P_PTP"],
        "pooled_DTP": bp["P_DTP"],
        "pooled_STP": bp["P_STP"],
        "pooled_EB": bp["P_EB"],
        "pooled_EBx2P": bp["P_EBx2P"],
        "pooled_PEB": bp["P_PEB"],
        "pooled_PEBx2P": bp["P_PEBx2P"],
        "pooled_SEB": bp["P_SEB"],
        "pooled_SEBx2P": bp["P_SEBx2P"],
        "pooled_BTP": bp["P_BTP"],
        "pooled_BEB": bp["P_BEB"],
        "pooled_BEBx2P": bp["P_BEBx2P"],
        "peak_rss_mb": sa["peak_rss_mb"],
    }])

    combined = pd.concat([base_row, b1, b2], ignore_index=True)
    combined.to_csv(scratch / "all_sensitivity_summary.csv", index=False)

    # 3. Hash all portable files inside ./fpp211
    portable_files = sorted(
        p for p in scratch.iterdir()
        if p.is_file() and p.name != "manifest_sha256.json"
    )
    products = {}
    for p in portable_files:
        products[p.name] = {
            "sha256": sha256_file(p),
            "bytes": p.stat().st_size,
        }

    manifest = {
        "target": {"epic": 211904757, "tic": 175264879, "gaia_dr4": "660995883467817472"},
        "verified_read_only_inputs": verified_inputs,
        "fpp211_portable_products": products,
    }
    (scratch / "manifest_sha256.json").write_text(json.dumps(manifest, indent=2))
    total_kb = sum(v["bytes"] for v in products.values()) / 1024.0
    print(f"Verified {len(verified_inputs)} read-only inputs and hashed {len(products)} portable products.")
    print(f"Total portable product size in ./fpp211: {total_kb:.1f} KB")
    print("\nCombined summary preview:")
    cols = [
        "config", "category", "sigma_ppm", "pooled_FPP", "jk_se_FPP",
        "pooled_NFPP", "pooled_STP", "pooled_EBx2P", "pooled_PEBx2P",
        "pooled_BEB", "pooled_BEBx2P",
    ]
    print(combined[cols].to_string(index=False))


if __name__ == "__main__":
    main()
