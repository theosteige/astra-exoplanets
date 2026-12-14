"""Suite B: Exhaustive adversarial sensitivity matrix for genuine unmodified TRICERATOPS
(mission='K2', parallel=False, drop_scenario=[], contrast_curve_file=None) on
EPIC 211904757 / TIC 175264879.

Covers:
  Group 1 (16 configs — data, noise, detrending, ephemeris, campaigns & pipelines):
    - Noise: OOT RMS, OOT MAD, 1.25x, 1.50x, 2.00x white noise
    - Detrending & windows: no flare clip, quadratic OOT poly, ±0.12 d, ±0.28 d
    - Ephemeris: discovery C5+C18 ephemeris vs joint C5+C16+C18
    - Campaign splits: C5+C18 discovery only, C16 holdout only
    - Alternate pipelines: K2SFF, PDCSAP (white & OOT RMS), raw undiluted SAP
  Group 2 (18 configs — stellar calibration, Galactic background, priors, cadence & apertures):
    - Stellar calibration: Gaia DR4 raw, Gaia DR4 ZP-corrected (-0.0676 mas), Gaia DR4 [Fe/H]=-0.34,
      low-density (-2sig M/+2sig R), high-density (+2sig M/-2sig R), Huber+16 EPIC,
      and M=0.335 (crossing the TRICERATOPS sample_q M=1/3 bug boundary)
    - Background & bandpass: Gaia DR3 empirical, upstream buggy-RA-deg TRILEGAL diagnostic,
      KEPMAG=14.058 bandpass-offset diagnostic
    - Priors & cadence: flatpriors=True, nsamples=40, TESS 2-min exptime misconfiguration diagnostic
    - Apertures & NFPP: Epoch 2017.5 PM optimal, circ r=2.5 pix (EVEREST/K2SFF scale),
      circ r=3.0 pix (TIC 175264881 activation threshold), full TPF stamp (42/55/49 pix),
      extreme circ r=4.0 pix (~50 pix)

Each config runs 3 independent seeds at N = 100,000 (N_eff = 300,000 pooled).
"""

from __future__ import annotations

import argparse
import gc
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

from k2_inputs import (
    DEPTH_NOMINAL,
    EXPTIME_K2_LC_D,
    PERIOD_DISC_D,
    T0_DISC_BKJD,
    load_aperture_geometry,
    prepare_folded_transit_lc,
)
from triceratops_harness import (
    TARGET_SCENARIOS,
    build_k2_target,
    jackknife_fpp,
    make_circular_aperture,
    peak_rss_mb,
    pool_all_scenarios,
    run_single_triceratops,
)


def build_configs(root: Path, scratch: Path) -> Dict[int, List[Dict[str, Any]]]:
    bg_true = scratch / "211904757_TRILEGAL.csv"
    bg_gaia = scratch / "211904757_gaia_background.csv"
    bg_bug = scratch / "211904757_TRILEGAL_unmodified_deg_bug.csv"

    lc_base = prepare_folded_transit_lc(
        root, kind="FCOR", campaigns=(5, 16, 18), poly_deg=1,
        half_window_d=0.20, oot_inner_d=0.055, clip_pos_sigma=3.5,
        label="FCOR_C5+16+18_d1_clip",
    )
    lc_noclip = prepare_folded_transit_lc(
        root, kind="FCOR", campaigns=(5, 16, 18), poly_deg=1,
        half_window_d=0.20, oot_inner_d=0.055, clip_pos_sigma=None,
        label="FCOR_C5+16+18_d1_noclip",
    )
    lc_d2 = prepare_folded_transit_lc(
        root, kind="FCOR", campaigns=(5, 16, 18), poly_deg=2,
        half_window_d=0.20, oot_inner_d=0.055, clip_pos_sigma=3.5,
        label="FCOR_C5+16+18_d2_clip",
    )
    lc_w12 = prepare_folded_transit_lc(
        root, kind="FCOR", campaigns=(5, 16, 18), poly_deg=1,
        half_window_d=0.12, oot_inner_d=0.055, clip_pos_sigma=3.5,
        label="FCOR_C5+16+18_win0p12",
    )
    lc_w28 = prepare_folded_transit_lc(
        root, kind="FCOR", campaigns=(5, 16, 18), poly_deg=1,
        half_window_d=0.28, oot_inner_d=0.055, clip_pos_sigma=3.5,
        label="FCOR_C5+16+18_win0p28",
    )
    lc_ephem_disc = prepare_folded_transit_lc(
        root, kind="FCOR", campaigns=(5, 16, 18), poly_deg=1,
        half_window_d=0.20, oot_inner_d=0.055, clip_pos_sigma=3.5,
        t0=T0_DISC_BKJD, period=PERIOD_DISC_D,
        label="FCOR_C5+16+18_ephem_disc",
    )
    lc_c518 = prepare_folded_transit_lc(
        root, kind="FCOR", campaigns=(5, 18), poly_deg=1,
        half_window_d=0.20, oot_inner_d=0.055, clip_pos_sigma=3.5,
        label="FCOR_C5+18_only",
    )
    lc_c16 = prepare_folded_transit_lc(
        root, kind="FCOR", campaigns=(16,), poly_deg=1,
        half_window_d=0.20, oot_inner_d=0.055, clip_pos_sigma=3.5,
        label="FCOR_C16_only",
    )
    lc_k2sff = prepare_folded_transit_lc(
        root, kind="K2SFF", campaigns=(5, 16, 18), poly_deg=1,
        half_window_d=0.20, oot_inner_d=0.055, clip_pos_sigma=3.5,
        label="K2SFF_C5+16+18_d1_clip",
    )
    lc_pdc = prepare_folded_transit_lc(
        root, kind="PDC", campaigns=(5, 16, 18), poly_deg=1,
        half_window_d=0.20, oot_inner_d=0.055, clip_pos_sigma=3.5,
        label="PDC_C5+16+18_d1_clip",
    )
    lc_sap = prepare_folded_transit_lc(
        root, kind="SAP", campaigns=(5, 16, 18), poly_deg=1,
        half_window_d=0.20, oot_inner_d=0.055, clip_pos_sigma=3.5,
        label="SAP_C5+16+18_d1_clip",
    )

    group1 = [
        dict(name="noise_oot_rms", cat="noise", lc=lc_base, sigma=lc_base.sigma_oot_rms, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="noise_oot_mad", cat="noise", lc=lc_base, sigma=lc_base.sigma_oot_mad, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="noise_red_1p25x", cat="noise", lc=lc_base, sigma=1.25 * lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="noise_red_1p50x", cat="noise", lc=lc_base, sigma=1.50 * lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="noise_red_2p00x", cat="noise", lc=lc_base, sigma=2.00 * lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="fcor_d1_noclip", cat="detrend", lc=lc_noclip, sigma=lc_noclip.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="fcor_d2_clip", cat="detrend", lc=lc_d2, sigma=lc_d2.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="fcor_win_0p12", cat="window", lc=lc_w12, sigma=lc_w12.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="fcor_win_0p28", cat="window", lc=lc_w28, sigma=lc_w28.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="fcor_ephem_disc", cat="ephemeris", lc=lc_ephem_disc, sigma=lc_ephem_disc.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="fcor_c5_c18_only", cat="campaign", lc=lc_c518, sigma=lc_c518.sigma_white, campaigns=(5, 18), bg=bg_true),
        dict(name="fcor_c16_only", cat="campaign", lc=lc_c16, sigma=lc_c16.sigma_white, campaigns=(16,), bg=bg_true),
        dict(name="k2sff_c5+16+18", cat="pipeline", lc=lc_k2sff, sigma=lc_k2sff.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="pdc_c5+16+18_white", cat="pipeline", lc=lc_pdc, sigma=lc_pdc.sigma_white, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="pdc_c5+16+18_ootrms", cat="pipeline", lc=lc_pdc, sigma=lc_pdc.sigma_oot_rms, campaigns=(5, 16, 18), bg=bg_true),
        dict(name="sap_raw_undiluted", cat="pipeline_neg", lc=lc_sap, sigma=lc_sap.sigma_white, campaigns=(5, 16, 18), bg=bg_true, dilution_corrected=False),
    ]

    ap_r25_pm = [make_circular_aperture(root, c, 2.5, use_epoch_20175=True) for c in (5, 16, 18)]
    ap_r30_pm = [make_circular_aperture(root, c, 3.0, use_epoch_20175=True) for c in (5, 16, 18)]
    ap_full_tpf = [load_aperture_geometry(root, c)["full_stamp_aperture"] for c in (5, 16, 18)]
    ap_r40_pm = [make_circular_aperture(root, c, 4.0, use_epoch_20175=True) for c in (5, 16, 18)]

    group2 = [
        dict(
            name="star_dr4_raw", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true,
            stellar={"mass": 0.3239, "rad": 0.3411, "Teff": 3522.0, "plx": 12.59034},
        ),
        dict(
            name="star_dr4_zpcorr", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true,
            stellar={"mass": 0.3223, "rad": 0.3396, "Teff": 3522.0, "plx": 12.65796},
        ),
        dict(
            name="star_dr4_metal_m034", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true,
            stellar={"mass": 0.3223, "rad": 0.3349, "Teff": 3522.0, "plx": 12.65796},
        ),
        dict(
            name="star_low_density", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true,
            stellar={"mass": 0.2830, "rad": 0.3610, "Teff": 3343.0, "plx": 12.59034},
        ),
        dict(
            name="star_high_density", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true,
            stellar={"mass": 0.3640, "rad": 0.3200, "Teff": 3657.0, "plx": 12.65796},
        ),
        dict(
            name="star_huber16_epic", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true,
            stellar={"mass": 0.3320, "rad": 0.3020, "Teff": 3732.0, "plx": 12.65796},
        ),
        dict(
            name="star_above_qbug_0p335", cat="stellar_diag", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true,
            stellar={"mass": 0.3350, "rad": 0.34056, "Teff": 3500.0, "plx": 12.5847},
        ),
        dict(name="bg_gaia_dr3_empirical", cat="background", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_gaia),
        dict(name="bg_trilegal_bugdeg", cat="background_diag", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_bug),
        dict(
            name="bg_kepmag_bandpass", cat="bandpass_diag", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true,
            stellar={"Tmag": 14.058},
        ),
        dict(name="priors_flat", cat="priors", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true, flatpriors=True),
        dict(name="cadence_nsamples_40", cat="cadence", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true, nsamples=40),
        dict(name="cadence_bug_tess2min", cat="cadence_diag", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true, exptime=0.00139),
        dict(name="aperture_opt_pm20175", cat="aperture", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true, use_pm_target=True),
        dict(name="aperture_circ_r2p5_pm", cat="aperture", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true, use_pm_target=True, custom_aps=ap_r25_pm),
        dict(name="aperture_circ_r3p0_pm", cat="aperture", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true, use_pm_target=True, custom_aps=ap_r30_pm),
        dict(name="aperture_full_tpf_pm", cat="aperture", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true, use_pm_target=True, custom_aps=ap_full_tpf),
        dict(name="aperture_circ_r4p0_pm", cat="aperture_extreme", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(5, 16, 18), bg=bg_true, use_pm_target=True, custom_aps=ap_r40_pm),
    ]
    return {1: group1, 2: group2}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--group", type=int, choices=[1, 2], required=True)
    parser.add_argument("--N", type=int, default=100000)
    args = parser.parse_args()

    scratch = Path(__file__).resolve().parent
    root = scratch.parent
    bg_true = scratch / "211904757_TRILEGAL.csv"

    t_all, aps_all, _ = build_k2_target(root, scratch, bg_true, campaigns=(5, 16, 18), search_radius_pix=15)
    t_all_pm, aps_all_pm, _ = build_k2_target(
        root, scratch, bg_true, campaigns=(5, 16, 18), search_radius_pix=15, propagate_target_epoch_20175=True
    )
    t_518, aps_518, _ = build_k2_target(root, scratch, bg_true, campaigns=(5, 18), search_radius_pix=15)
    t_16, aps_16, _ = build_k2_target(root, scratch, bg_true, campaigns=(16,), search_radius_pix=15)

    target_map = {
        ((5, 16, 18), False): (t_all, aps_all),
        ((5, 16, 18), True): (t_all_pm, aps_all_pm),
        ((5, 18), False): (t_518, aps_518),
        ((16,), False): (t_16, aps_16),
    }

    groups = build_configs(root, scratch)
    cfgs = groups[args.group]
    seeds = [3101, 3102, 3103]

    runs_path = scratch / f"suite_b{args.group}_runs.csv"
    summary_path = scratch / f"suite_b{args.group}_summary.csv"
    all_runs: List[Dict[str, Any]] = []
    summaries: List[Dict[str, Any]] = []

    print(
        f"=== Running Suite B Group {args.group}: {len(cfgs)} configs x {len(seeds)} seeds (N={args.N:,}, parallel=False) ===",
        flush=True,
    )
    for cfg in cfgs:
        use_pm = cfg.get("use_pm_target", False)
        base_t, base_aps = target_map[(cfg["campaigns"], use_pm)]
        aps = cfg.get("custom_aps", base_aps)
        lnz_list: List[Dict[str, float]] = []
        seed_fpps: List[float] = []
        seed_nfpps: List[float] = []
        last_nearby_n = 0
        last_nearby_ids = ""

        for seed in seeds:
            r = run_single_triceratops(
                base_target=base_t,
                apertures=aps,
                lc=cfg["lc"],
                sigma_flux=cfg["sigma"],
                tdepth=DEPTH_NOMINAL,
                N=args.N,
                seed=seed,
                dilution_corrected=cfg.get("dilution_corrected", True),
                flatpriors=cfg.get("flatpriors", False),
                exptime=cfg.get("exptime", EXPTIME_K2_LC_D),
                nsamples=cfg.get("nsamples", 20),
                parallel=False,
                stellar_overrides=cfg.get("stellar"),
                bg_csv=cfg["bg"],
                run_label=f"{cfg['name']}_s{seed}",
            )
            lnz_list.append(r["all_lnZ"])
            seed_fpps.append(r["FPP"])
            seed_nfpps.append(r["NFPP"])
            last_nearby_n = r["n_nearby_positive_tdepth"]
            last_nearby_ids = r["nearby_active_ids"]
            row = {
                k: v for k, v in r.items()
                if k not in ("probs_df", "scen_lnZ", "all_lnZ", "stars_df")
            }
            row["config"] = cfg["name"]
            row["category"] = cfg["cat"]
            for s in TARGET_SCENARIOS:
                row[f"lnZ_{s}"] = r["scen_lnZ"][s]
            # Record any nearby star lnZ if present
            for k_lnz, v_lnz in r["all_lnZ"].items():
                if not k_lnz.startswith("175264879:"):
                    row[f"lnZ_nbr_{k_lnz.replace(':', '_')}"] = v_lnz
            all_runs.append(row)
            gc.collect()

        pooled = pool_all_scenarios(lnz_list)
        jk = jackknife_fpp(lnz_list)
        srow = {
            "config": cfg["name"],
            "category": cfg["cat"],
            "lc_label": cfg["lc"].label,
            "n_points": cfg["lc"].n_points,
            "sigma_ppm": cfg["sigma"] * 1e6,
            "N_per_seed": args.N,
            "N_eff_pooled": args.N * len(seeds),
            "n_nearby_active": last_nearby_n,
            "nearby_active_ids": last_nearby_ids,
            "pooled_FPP": jk["pooled_FPP"],
            "jk_se_FPP": jk["jackknife_se_FPP"],
            "seed_FPP_mean": float(np.mean(seed_fpps)),
            "seed_FPP_sd": float(np.std(seed_fpps, ddof=1)),
            "seed_FPP_min": float(np.min(seed_fpps)),
            "seed_FPP_max": float(np.max(seed_fpps)),
            "pooled_NFPP": jk["pooled_NFPP"],
            "jk_se_NFPP": jk["jackknife_se_NFPP"],
            "seed_NFPP_mean": float(np.mean(seed_nfpps)),
            "pooled_TP": pooled["P_TP"],
            "pooled_PTP": pooled["P_PTP"],
            "pooled_DTP": pooled["P_DTP"],
            "pooled_STP": pooled["P_STP"],
            "pooled_EB": pooled["P_EB"],
            "pooled_EBx2P": pooled["P_EBx2P"],
            "pooled_PEB": pooled["P_PEB"],
            "pooled_PEBx2P": pooled["P_PEBx2P"],
            "pooled_SEB": pooled["P_SEB"],
            "pooled_SEBx2P": pooled["P_SEBx2P"],
            "pooled_BTP": pooled["P_BTP"],
            "pooled_BEB": pooled["P_BEB"],
            "pooled_BEBx2P": pooled["P_BEBx2P"],
            "peak_rss_mb": peak_rss_mb(),
        }
        summaries.append(srow)
        print(
            f"  {cfg['name']:24s} (sig={cfg['sigma']*1e6:5.1f}ppm): "
            f"FPP={jk['pooled_FPP']:.4f}±{jk['jackknife_se_FPP']:.4f} "
            f"[{np.min(seed_fpps):.4f}-{np.max(seed_fpps):.4f}] | "
            f"NFPP={jk['pooled_NFPP']:.5f} (act={last_nearby_n}) | "
            f"TP={pooled['P_TP']:.3f} PTP={pooled['P_PTP']:.3f} STP={pooled['P_STP']:.3f} "
            f"EBx2={pooled['P_EBx2P']:.3f} PEBx2={pooled['P_PEBx2P']:.3f} "
            f"BEB+2={pooled['P_BEB']+pooled['P_BEBx2P']:.4f} rss={peak_rss_mb():.0f}MB",
            flush=True,
        )
        pd.DataFrame(all_runs).to_csv(runs_path, index=False)
        pd.DataFrame(summaries).to_csv(summary_path, index=False)

    print(f"\nSuite B Group {args.group} complete. Peak RSS = {peak_rss_mb():.1f} MB", flush=True)


if __name__ == "__main__":
    main()
