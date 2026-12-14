"""Suite A: Repeated-seed finite Monte Carlo variability and convergence study
for genuine TRICERATOPS (mission='K2', parallel=False) on EPIC 212609826.

Runs:
- 5 independent seeds at N = 50,000 (N_eff = 250,000 pooled)
- 10 independent seeds at N = 200,000 (N_eff = 2,000,000 pooled)

Computes per-seed spread AND unbiased pooled log-evidences
(logsumexp(lnZ_k) - log(K)) with leave-one-out jackknife uncertainties.
"""

from __future__ import annotations

import gc
import json
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from k2_inputs import DEPTH_NOMINAL, EXPTIME_K2_LC_D, prepare_folded_transit_lc
from triceratops_harness import (
    TIC_ID,
    build_k2_target,
    peak_rss_mb,
    run_single_triceratops,
)

SCENARIOS = [
    "TP", "EB", "EBx2P",
    "PTP", "PEB", "PEBx2P",
    "STP", "SEB", "SEBx2P",
    "DTP", "DEB", "DEBx2P",
    "BTP", "BEB", "BEBx2P",
]


def pool_lnz(lnz_rows: List[Dict[str, float]]) -> Dict[str, float]:
    """Unbiased pooled probabilities from K independent equal-N MC runs."""
    K = len(lnz_rows)
    pooled_lnz = {}
    for s in SCENARIOS:
        vals = np.array([r[s] for r in lnz_rows], dtype=float)
        finite = vals[np.isfinite(vals)]
        if len(finite) == 0:
            pooled_lnz[s] = -np.inf
        else:
            # All K runs contribute weight 1/K; -inf entries contribute 0 to mean
            pooled_lnz[s] = float(logsumexp(finite) - np.log(K))
    arr = np.array([pooled_lnz[s] for s in SCENARIOS], dtype=float)
    lse = float(logsumexp(arr))
    probs = np.exp(arr - lse)
    out = {f"P_{s}": float(p) for s, p in zip(SCENARIOS, probs)}
    out["FPP"] = float(1.0 - (out["P_TP"] + out["P_PTP"] + out["P_DTP"]))
    out["P_TP_total"] = float(out["P_TP"] + out["P_PTP"] + out["P_DTP"])
    out["pooled_lnZ"] = pooled_lnz
    return out


def jackknife_fpp(lnz_rows: List[Dict[str, float]]) -> Dict[str, float]:
    K = len(lnz_rows)
    full = pool_lnz(lnz_rows)["FPP"]
    jk = []
    for i in range(K):
        sub = [r for j, r in enumerate(lnz_rows) if j != i]
        jk.append(pool_lnz(sub)["FPP"])
    jk_arr = np.array(jk, dtype=float)
    jk_mean = float(np.mean(jk_arr))
    jk_se = float(np.sqrt((K - 1) / K * np.sum((jk_arr - jk_mean) ** 2)))
    return {"pooled_FPP": full, "jackknife_se": jk_se, "jk_min": float(np.min(jk_arr)), "jk_max": float(np.max(jk_arr))}


def main() -> None:
    scratch = Path(__file__).resolve().parent
    root = scratch.parent
    bg_true = scratch / "212609826_TRILEGAL.csv"

    lc = prepare_folded_transit_lc(
        root,
        kind="PDC",
        campaigns=(6, 17),
        nharm=5,
        poly_deg=2,
        half_window_d=0.16,
        clip_pos_sigma=3.5,
        label="PDC_C6+17_h5_clip",
    )

    # Save portable folded baseline light curve CSV for provenance
    lc_df = pd.DataFrame({
        "time_from_mid_d": lc.time_from_mid_d,
        "flux": lc.flux,
        "campaign": lc.campaign_ids,
        "cycle": lc.cycle_ids,
    })
    lc_df.to_csv(scratch / "baseline_folded_lc_pdc.csv", index=False)

    base_target, opt_aps, tpf_meta = build_k2_target(
        root=root,
        scratch_dir=scratch,
        bg_csv=bg_true,
        campaigns=(6, 17),
        search_radius_pix=15,
    )

    all_rows = []
    summary_blocks = {}

    for block_name, n_draws, seeds in [
        ("mc_50k_x5", 50000, [5001, 5002, 5003, 5004, 5005]),
        ("mc_200k_x10", 200000, [2001, 2002, 2003, 2004, 2005, 2006, 2007, 2008, 2009, 2010]),
    ]:
        lnz_list = []
        block_rows = []
        print(f"\n=== Running {block_name} (N={n_draws} x {len(seeds)} seeds, parallel=False) ===", flush=True)
        for seed in seeds:
            r = run_single_triceratops(
                base_target, opt_aps, lc,
                sigma_flux=lc.sigma_white,
                tdepth=DEPTH_NOMINAL,
                N=n_draws,
                seed=seed,
                dilution_corrected=True,
                flatpriors=False,
                exptime=EXPTIME_K2_LC_D,
                nsamples=20,
                parallel=False,
                run_label=f"{block_name}_s{seed}",
            )
            lnz_list.append(r["scen_lnZ"])
            row = {k: v for k, v in r.items() if k not in ("probs_df", "scen_lnZ")}
            row["block"] = block_name
            for s in SCENARIOS:
                row[f"lnZ_{s}"] = r["scen_lnZ"][s]
            block_rows.append(row)
            all_rows.append(row)
            print(
                f"  seed={seed}: FPP={r['FPP']:.5f} (TP={r['P_TP']:.4f} PTP={r['P_PTP']:.4f} "
                f"DTP={r['P_DTP']:.4f} | STP={r['P_STP']:.4f} EBx2={r['P_EBx2P']:.4f} "
                f"PEBx2={r['P_PEBx2P']:.4f} BEB+2={r['P_BEB']+r['P_BEBx2P']:.5f}) "
                f"dt={r['elapsed_s']:.1f}s rss={r['peak_rss_mb']:.1f}MB",
                flush=True,
            )
            gc.collect()
            pd.DataFrame(all_rows).to_csv(scratch / "suite_a_mc_runs.csv", index=False)

        fpps = np.array([r["FPP"] for r in block_rows])
        stps = np.array([r["P_STP"] for r in block_rows])
        ebx2 = np.array([r["P_EBx2P"] for r in block_rows])
        pooled = pool_lnz(lnz_list)
        jk = jackknife_fpp(lnz_list)
        summary_blocks[block_name] = {
            "N_per_seed": n_draws,
            "n_seeds": len(seeds),
            "N_eff_pooled": n_draws * len(seeds),
            "seed_FPP_mean": float(np.mean(fpps)),
            "seed_FPP_sd": float(np.std(fpps, ddof=1)),
            "seed_FPP_min": float(np.min(fpps)),
            "seed_FPP_max": float(np.max(fpps)),
            "seed_STP_mean": float(np.mean(stps)),
            "seed_STP_sd": float(np.std(stps, ddof=1)),
            "seed_EBx2P_mean": float(np.mean(ebx2)),
            "seed_EBx2P_sd": float(np.std(ebx2, ddof=1)),
            "pooled": pooled,
            "jackknife": jk,
        }
        print(
            f"  >> {block_name} summary: seed FPP = {np.mean(fpps):.4f} ± {np.std(fpps, ddof=1):.4f} "
            f"[{np.min(fpps):.4f}, {np.max(fpps):.4f}] | "
            f"POOLED (N_eff={n_draws*len(seeds):,}) FPP = {jk['pooled_FPP']:.5f} ± {jk['jackknife_se']:.5f} "
            f"(TP={pooled['P_TP']:.4f}, PTP={pooled['P_PTP']:.4f}, DTP={pooled['P_DTP']:.4f}, "
            f"STP={pooled['P_STP']:.4f}, EBx2P={pooled['P_EBx2P']:.4f}, PEBx2P={pooled['P_PEBx2P']:.4f}, "
            f"BEB+2={pooled['P_BEB']+pooled['P_BEBx2P']:.5f})",
            flush=True,
        )

    out_json = {
        "tpf_meta": tpf_meta,
        "peak_rss_mb": peak_rss_mb(),
        "blocks": summary_blocks,
    }
    (scratch / "suite_a_mc_summary.json").write_text(json.dumps(out_json, indent=2))
    print(f"\nSuite A complete. Peak RSS = {peak_rss_mb():.1f} MB", flush=True)


if __name__ == "__main__":
    main()
