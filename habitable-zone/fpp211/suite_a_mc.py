"""Suite A: Repeated-seed finite Monte Carlo variability and convergence study
for genuine unmodified TRICERATOPS (mission='K2', parallel=False) on
EPIC 211904757 / TIC 175264879 (K2 C5+C16+C18 EVEREST FCOR baseline).

Runs:
- 5 independent seeds at N = 50,000  (N_eff = 250,000 pooled)
- 15 independent seeds at N = 200,000 (N_eff = 3,000,000 pooled)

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

from k2_inputs import DEPTH_NOMINAL, EXPTIME_K2_LC_D, prepare_folded_transit_lc
from triceratops_harness import (
    TARGET_SCENARIOS,
    build_k2_target,
    jackknife_fpp,
    peak_rss_mb,
    pool_all_scenarios,
    run_single_triceratops,
)


def main() -> None:
    scratch = Path(__file__).resolve().parent
    root = scratch.parent
    bg_true = scratch / "211904757_TRILEGAL.csv"

    lc = prepare_folded_transit_lc(
        root,
        kind="FCOR",
        campaigns=(5, 16, 18),
        poly_deg=1,
        half_window_d=0.20,
        oot_inner_d=0.055,
        clip_pos_sigma=3.5,
        label="FCOR_C5+16+18_d1_clip",
    )

    # Save portable folded baseline light curve CSV (no absolute paths)
    pd.DataFrame({
        "time_from_mid_d": lc.time_from_mid_d,
        "flux": lc.flux,
        "campaign": lc.campaign_ids,
        "cycle": lc.cycle_ids,
    }).to_csv(scratch / "baseline_folded_lc_fcor.csv", index=False)

    base_target, opt_aps, tpf_meta = build_k2_target(
        root=root,
        scratch_dir=scratch,
        bg_csv=bg_true,
        campaigns=(5, 16, 18),
        search_radius_pix=15,
    )

    all_rows: List[Dict] = []
    summary_blocks: Dict[str, Dict] = {}

    for block_name, n_draws, seeds in [
        ("mc_50k_x5", 50000, [5001, 5002, 5003, 5004, 5005]),
        ("mc_200k_x15", 200000, list(range(2001, 2016))),
    ]:
        lnz_list: List[Dict[str, float]] = []
        block_rows: List[Dict] = []
        print(
            f"\n=== Running {block_name} (N={n_draws:,} x {len(seeds)} seeds, parallel=False) ===",
            flush=True,
        )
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
            lnz_list.append(r["all_lnZ"])
            row = {
                k: v for k, v in r.items()
                if k not in ("probs_df", "scen_lnZ", "all_lnZ", "stars_df")
            }
            row["block"] = block_name
            for s in TARGET_SCENARIOS:
                row[f"lnZ_{s}"] = r["scen_lnZ"][s]
            block_rows.append(row)
            all_rows.append(row)
            print(
                f"  seed={seed}: FPP={r['FPP']:.5f} NFPP={r['NFPP']:.5f} "
                f"(TP={r['P_TP']:.4f} PTP={r['P_PTP']:.4f} DTP={r['P_DTP']:.4f} | "
                f"STP={r['P_STP']:.4f} EBx2={r['P_EBx2P']:.4f} PEBx2={r['P_PEBx2P']:.4f} "
                f"SEBx2={r['P_SEBx2P']:.4f} BEB+2={r['P_BEB']+r['P_BEBx2P']:.5f}) "
                f"dt={r['elapsed_s']:.1f}s rss={r['peak_rss_mb']:.1f}MB",
                flush=True,
            )
            gc.collect()
            pd.DataFrame(all_rows).to_csv(scratch / "suite_a_mc_runs.csv", index=False)

        fpps = np.array([r["FPP"] for r in block_rows])
        stps = np.array([r["P_STP"] for r in block_rows])
        ebx2 = np.array([r["P_EBx2P"] for r in block_rows])
        pebx2 = np.array([r["P_PEBx2P"] for r in block_rows])
        pooled = pool_all_scenarios(lnz_list)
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
            "seed_PEBx2P_mean": float(np.mean(pebx2)),
            "seed_PEBx2P_sd": float(np.std(pebx2, ddof=1)),
            "pooled": pooled,
            "jackknife": jk,
        }
        print(
            f"  >> {block_name} summary: seed FPP = {np.mean(fpps):.4f} ± {np.std(fpps, ddof=1):.4f} "
            f"[{np.min(fpps):.4f}, {np.max(fpps):.4f}] | "
            f"POOLED (N_eff={n_draws*len(seeds):,}) FPP = {jk['pooled_FPP']:.5f} ± {jk['jackknife_se_FPP']:.5f}, "
            f"NFPP = {jk['pooled_NFPP']:.5f} | "
            f"TP={pooled['P_TP']:.4f}, PTP={pooled['P_PTP']:.4f}, DTP={pooled['P_DTP']:.4f}, "
            f"STP={pooled['P_STP']:.4f}, EBx2P={pooled['P_EBx2P']:.4f}, PEBx2P={pooled['P_PEBx2P']:.4f}, "
            f"SEBx2P={pooled['P_SEBx2P']:.4f}, BEB+2={pooled['P_BEB']+pooled['P_BEBx2P']:.5f}",
            flush=True,
        )

    out_json = {
        "lc_meta": {
            "label": lc.label,
            "n_events": lc.n_events,
            "n_points": lc.n_points,
            "n_in_transit": lc.n_in_transit,
            "sigma_white_ppm": lc.sigma_white * 1e6,
            "sigma_oot_rms_ppm": lc.sigma_oot_rms * 1e6,
            "beta_red": lc.beta_red,
            "t0_bkjd": lc.t0_bkjd,
            "period_d": lc.period_d,
            "source_hashes": lc.source_hashes,
        },
        "tpf_meta": tpf_meta,
        "peak_rss_mb": peak_rss_mb(),
        "blocks": summary_blocks,
    }
    (scratch / "suite_a_mc_summary.json").write_text(json.dumps(out_json, indent=2))
    print(f"\nSuite A complete. Peak RSS = {peak_rss_mb():.1f} MB", flush=True)


if __name__ == "__main__":
    main()
