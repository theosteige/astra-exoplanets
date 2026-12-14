"""Suite B: Adversarial sensitivity matrix for genuine TRICERATOPS (mission='K2',
parallel=False) on EPIC 212609826 / TIC 178927572.

Covers:
  Group 1 (data, noise & provenance):
    - Noise levels (OOT RMS, 1.25x, 1.50x, 2.00x white noise)
    - Detrending (no flare clip, no harmonic rotation removal)
    - Phase window width (±0.12 d, ±0.22 d)
    - Campaign split (C6 only, C17 only)
    - Alternate K2 pipelines (K2SFF, EVEREST+k2phot ALT, raw undiluted SAP)
  Group 2 (stellar assumptions, background, priors, cadence & aperture):
    - Alternate stellar parameters (Gaia DR4, Teff 3435, low/high density, warm MS M dwarf)
    - Background models (Gaia DR3 empirical sensitivity, upstream buggy-RA-deg TRILEGAL diagnostic,
      KEPMAG bandpass offset diagnostic)
    - Priors (flatpriors=True)
    - Cadence supersampling (nsamples=40) and TESS-2min-exptime misconfiguration diagnostic
    - Wide aperture (3.35-pixel radius, 36 pixels) dilution/NFPP check

Each config runs 3 independent seeds at N = 100,000 (N_eff = 300,000 pooled) with
parallel=False, drop_scenario=[], contrast_curve_file=None.
"""

from __future__ import annotations

import argparse
import gc
import json
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

from k2_inputs import DEPTH_NOMINAL, EXPTIME_K2_LC_D, load_tpf_geometry, prepare_folded_transit_lc
from suite_a_mc import SCENARIOS, jackknife_fpp, pool_lnz
from triceratops_harness import build_k2_target, peak_rss_mb, run_single_triceratops


def make_circular_aperture(root: Path, camp: int, radius_pix: float) -> np.ndarray:
    """Build circular pixel aperture of given radius centered on target WCS position."""
    geom = load_tpf_geometry(root, camp)
    h, w = geom["ap_mask"].shape
    px, py = geom["wcs"].all_world2pix(199.67332230304, -10.3674051234982, 0)
    cx = geom["col0"] + float(px)
    cy = geom["row0"] + float(py)
    cols = np.arange(geom["col0"], geom["col0"] + w)
    rows = np.arange(geom["row0"], geom["row0"] + h)
    cc, rr = np.meshgrid(cols, rows)
    dist = np.hypot(cc - cx, rr - cy)
    sel = dist <= radius_pix
    return np.column_stack([cc[sel], rr[sel]])


def build_configs(root: Path, scratch: Path) -> Dict[int, List[Dict[str, Any]]]:
    bg_true = scratch / "212609826_TRILEGAL.csv"
    bg_gaia = scratch / "212609826_gaia_background.csv"
    bg_bug = scratch / "212609826_TRILEGAL_unmodified_deg_bug.csv"

    lc_base = prepare_folded_transit_lc(
        root, kind="PDC", campaigns=(6, 17), nharm=5, poly_deg=2,
        half_window_d=0.16, clip_pos_sigma=3.5, label="PDC_C6+17_h5_clip"
    )
    lc_noclip = prepare_folded_transit_lc(
        root, kind="PDC", campaigns=(6, 17), nharm=5, poly_deg=2,
        half_window_d=0.16, clip_pos_sigma=None, label="PDC_C6+17_h5_noclip"
    )
    lc_h0 = prepare_folded_transit_lc(
        root, kind="PDC", campaigns=(6, 17), nharm=0, poly_deg=2,
        half_window_d=0.16, clip_pos_sigma=None, label="PDC_C6+17_h0_poly2"
    )
    lc_w12 = prepare_folded_transit_lc(
        root, kind="PDC", campaigns=(6, 17), nharm=5, poly_deg=2,
        half_window_d=0.12, clip_pos_sigma=3.5, label="PDC_C6+17_win0p12"
    )
    lc_w22 = prepare_folded_transit_lc(
        root, kind="PDC", campaigns=(6, 17), nharm=5, poly_deg=2,
        half_window_d=0.22, clip_pos_sigma=3.5, label="PDC_C6+17_win0p22"
    )
    lc_c6 = prepare_folded_transit_lc(
        root, kind="PDC", campaigns=(6,), nharm=5, poly_deg=2,
        half_window_d=0.16, clip_pos_sigma=3.5, label="PDC_C6_only"
    )
    lc_c17 = prepare_folded_transit_lc(
        root, kind="PDC", campaigns=(17,), nharm=5, poly_deg=2,
        half_window_d=0.16, clip_pos_sigma=3.5, label="PDC_C17_only"
    )
    lc_k2sff = prepare_folded_transit_lc(
        root, kind="K2SFF", campaigns=(6, 17), nharm=5, poly_deg=2,
        half_window_d=0.16, clip_pos_sigma=3.5, label="K2SFF_C6+17_h5_clip"
    )
    lc_alt = prepare_folded_transit_lc(
        root, kind="ALT", campaigns=(6, 17), nharm=5, poly_deg=2,
        half_window_d=0.16, clip_pos_sigma=3.5, label="ALT_C6+17_h5_clip"
    )
    lc_sap = prepare_folded_transit_lc(
        root, kind="SAP", campaigns=(6, 17), nharm=5, poly_deg=2,
        half_window_d=0.16, clip_pos_sigma=3.5, label="SAP_C6+17_h5_clip"
    )

    group1 = [
        dict(name="noise_oot_rms", cat="noise", lc=lc_base, sigma=lc_base.sigma_oot_rms, campaigns=(6, 17), bg=bg_true),
        dict(name="noise_red_1p25x", cat="noise", lc=lc_base, sigma=1.25 * lc_base.sigma_white, campaigns=(6, 17), bg=bg_true),
        dict(name="noise_red_1p50x", cat="noise", lc=lc_base, sigma=1.50 * lc_base.sigma_white, campaigns=(6, 17), bg=bg_true),
        dict(name="noise_red_2p00x", cat="noise", lc=lc_base, sigma=2.00 * lc_base.sigma_white, campaigns=(6, 17), bg=bg_true),
        dict(name="pdc_h5_noclip", cat="detrend", lc=lc_noclip, sigma=lc_noclip.sigma_white, campaigns=(6, 17), bg=bg_true),
        dict(name="pdc_h0_poly2", cat="detrend", lc=lc_h0, sigma=lc_h0.sigma_red_inflated, campaigns=(6, 17), bg=bg_true),
        dict(name="pdc_win_0p12", cat="window", lc=lc_w12, sigma=lc_w12.sigma_white, campaigns=(6, 17), bg=bg_true),
        dict(name="pdc_win_0p22", cat="window", lc=lc_w22, sigma=lc_w22.sigma_white, campaigns=(6, 17), bg=bg_true),
        dict(name="pdc_c6_only", cat="campaign", lc=lc_c6, sigma=lc_c6.sigma_white, campaigns=(6,), bg=bg_true),
        dict(name="pdc_c17_only", cat="campaign", lc=lc_c17, sigma=lc_c17.sigma_white, campaigns=(17,), bg=bg_true),
        dict(name="k2sff_c6+17", cat="pipeline", lc=lc_k2sff, sigma=lc_k2sff.sigma_white, campaigns=(6, 17), bg=bg_true),
        dict(name="alt_everest_k2phot", cat="pipeline", lc=lc_alt, sigma=lc_alt.sigma_white, campaigns=(6, 17), bg=bg_true),
        dict(name="sap_raw_undiluted", cat="pipeline", lc=lc_sap, sigma=lc_sap.sigma_white, campaigns=(6, 17), bg=bg_true, dilution_corrected=False),
    ]

    wide_aps = [make_circular_aperture(root, 6, 3.35), make_circular_aperture(root, 17, 3.35)]

    group2 = [
        dict(
            name="star_gaia_dr4", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true,
            stellar={"mass": 0.185, "rad": 0.216, "Teff": 3203.0, "plx": 14.7231},
        ),
        dict(
            name="star_teff_3435", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true,
            stellar={"mass": 0.185, "rad": 0.216, "Teff": 3435.0, "plx": 14.7231},
        ),
        dict(
            name="star_low_density", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true,
            stellar={"mass": 0.165, "rad": 0.224, "Teff": 3158.0, "plx": 14.6419},
        ),
        dict(
            name="star_high_density", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true,
            stellar={"mass": 0.206, "rad": 0.210, "Teff": 3203.0, "plx": 14.7231},
        ),
        dict(
            name="star_warm_ms_3435", cat="stellar", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true,
            stellar={"mass": 0.280, "rad": 0.290, "Teff": 3435.0, "plx": 14.7231},
        ),
        dict(name="bg_gaia_dr3_empirical", cat="background", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_gaia),
        dict(name="bg_trilegal_bugdeg", cat="background_diag", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_bug),
        dict(
            name="bg_kepmag_bandpass", cat="bandpass_diag", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true,
            stellar={"Tmag": 14.978},
        ),
        dict(name="priors_flat", cat="priors", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true, flatpriors=True),
        dict(name="cadence_nsamples_40", cat="cadence", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true, nsamples=40),
        dict(name="cadence_bug_tess2min", cat="cadence_diag", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true, exptime=0.00139),
        dict(name="aperture_wide_3p35pix", cat="aperture", lc=lc_base, sigma=lc_base.sigma_white, campaigns=(6, 17), bg=bg_true, custom_aps=wide_aps),
    ]
    return {1: group1, 2: group2}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--group", type=int, choices=[1, 2], required=True)
    parser.add_argument("--N", type=int, default=100000)
    args = parser.parse_args()

    scratch = Path(__file__).resolve().parent
    root = scratch.parent
    bg_true = scratch / "212609826_TRILEGAL.csv"

    # Build base targets for (6,17), (6,), and (17,) once
    t_both, aps_both, _ = build_k2_target(root, scratch, bg_true, campaigns=(6, 17), search_radius_pix=15)
    t_c6, aps_c6, _ = build_k2_target(root, scratch, bg_true, campaigns=(6,), search_radius_pix=15)
    t_c17, aps_c17, _ = build_k2_target(root, scratch, bg_true, campaigns=(17,), search_radius_pix=15)
    target_map = {(6, 17): (t_both, aps_both), (6,): (t_c6, aps_c6), (17,): (t_c17, aps_c17)}

    groups = build_configs(root, scratch)
    cfgs = groups[args.group]
    seeds = [3101, 3102, 3103]

    runs_path = scratch / f"suite_b{args.group}_runs.csv"
    summary_path = scratch / f"suite_b{args.group}_summary.csv"
    all_runs: List[Dict[str, Any]] = []
    summaries: List[Dict[str, Any]] = []

    print(f"=== Running Suite B Group {args.group}: {len(cfgs)} configs x {len(seeds)} seeds (N={args.N}, parallel=False) ===", flush=True)
    for cfg in cfgs:
        base_t, base_aps = target_map[cfg["campaigns"]]
        aps = cfg.get("custom_aps", base_aps)
        lnz_list = []
        seed_fpps = []
        seed_nfpps = []
        seed_stps = []
        seed_ebx2 = []
        seed_beb = []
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
            lnz_list.append(r["scen_lnZ"])
            seed_fpps.append(r["FPP"])
            seed_nfpps.append(r["NFPP"])
            seed_stps.append(r["P_STP"])
            seed_ebx2.append(r["P_EBx2P"])
            seed_beb.append(r["P_BEB"] + r["P_BEBx2P"])
            row = {k: v for k, v in r.items() if k not in ("probs_df", "scen_lnZ")}
            row["config"] = cfg["name"]
            row["category"] = cfg["cat"]
            for s in SCENARIOS:
                row[f"lnZ_{s}"] = r["scen_lnZ"][s]
            all_runs.append(row)
            gc.collect()

        pooled = pool_lnz(lnz_list)
        jk = jackknife_fpp(lnz_list)
        srow = {
            "config": cfg["name"],
            "category": cfg["cat"],
            "lc_label": cfg["lc"].label,
            "n_points": cfg["lc"].n_points,
            "sigma_ppm": cfg["sigma"] * 1e6,
            "N_per_seed": args.N,
            "N_eff_pooled": args.N * len(seeds),
            "pooled_FPP": jk["pooled_FPP"],
            "jk_se_FPP": jk["jackknife_se"],
            "seed_FPP_mean": float(np.mean(seed_fpps)),
            "seed_FPP_sd": float(np.std(seed_fpps, ddof=1)),
            "seed_FPP_min": float(np.min(seed_fpps)),
            "seed_FPP_max": float(np.max(seed_fpps)),
            "NFPP": float(np.mean(seed_nfpps)),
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
            f"  {cfg['name']:24s} (sig={cfg['sigma']*1e6:5.0f}ppm): "
            f"pooled_FPP={jk['pooled_FPP']:.4f}±{jk['jackknife_se']:.4f} "
            f"[seeds {np.min(seed_fpps):.4f}-{np.max(seed_fpps):.4f}] | "
            f"TP={pooled['P_TP']:.3f} PTP={pooled['P_PTP']:.3f} STP={pooled['P_STP']:.3f} "
            f"EB={pooled['P_EB']:.3f} EBx2={pooled['P_EBx2P']:.3f} BEB+2={pooled['P_BEB']+pooled['P_BEBx2P']:.4f} "
            f"NFPP={srow['NFPP']:.4f} rss={peak_rss_mb():.0f}MB",
            flush=True,
        )
        pd.DataFrame(all_runs).to_csv(runs_path, index=False)
        pd.DataFrame(summaries).to_csv(summary_path, index=False)

    print(f"\nSuite B Group {args.group} complete. Peak RSS = {peak_rss_mb():.1f} MB", flush=True)


if __name__ == "__main__":
    main()
