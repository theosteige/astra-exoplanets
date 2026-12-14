"""Pilot benchmark, aperture dilution scan, and initial TRICERATOPS audit
for EPIC 211904757 / TIC 175264879 (mission='K2').

Checks:
1. Local K2 C5/C16/C18 optimal apertures + circular aperture sweep (r=2.0..4.5 pix)
   and proper-motion epoch (J2000 vs 2017.5) dilution / nearby-star activation.
2. `parallel=False` vs `parallel=True` runtime, RSS, and upstream k-bug comparison.
3. Exact seed determinism and 3-seed pilot MC scatter at N=100,000 (parallel=False).
4. Background population comparison: true-pointing TRILEGAL v1.6 vs Gaia DR3 empirical
   vs upstream buggy-RA-deg TRILEGAL v1.6.
"""

from __future__ import annotations

import copy
from pathlib import Path

import numpy as np
import pandas as pd

from k2_inputs import DEPTH_NOMINAL, EXPTIME_K2_LC_D, prepare_folded_transit_lc
from triceratops_harness import (
    build_k2_target,
    make_circular_aperture,
    peak_rss_mb,
    run_single_triceratops,
)


def main() -> None:
    scratch = Path(__file__).resolve().parent
    root = scratch.parent

    bg_true = scratch / "211904757_TRILEGAL.csv"
    bg_gaia = scratch / "211904757_gaia_background.csv"
    bg_bug = scratch / "211904757_TRILEGAL_unmodified_deg_bug.csv"
    for p in (bg_true, bg_gaia, bg_bug):
        if not p.exists():
            raise FileNotFoundError(f"Missing required background file: {p}")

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

    base_target, opt_aps, ap_meta = build_k2_target(
        root=root,
        scratch_dir=scratch,
        bg_csv=bg_true,
        campaigns=(5, 16, 18),
        search_radius_pix=15,
        propagate_target_epoch_20175=False,
    )
    base_target_pm, _, _ = build_k2_target(
        root=root,
        scratch_dir=scratch,
        bg_csv=bg_true,
        campaigns=(5, 16, 18),
        search_radius_pix=15,
        propagate_target_epoch_20175=True,
    )

    # 1. Aperture sweep for TIC 175264881 activation
    print("=== Aperture sweep (C5+C16+C18) for target & nearest neighbor TIC 175264881 ===", flush=True)
    ap_rows = []
    for epoch_lbl, tgt, use_pm in [("J2000_TIC", base_target, False), ("Epoch2017.5_PM", base_target_pm, True)]:
        configs_ap = [("K2_opt_6_7_6", opt_aps)] + [
            (f"circ_r{r:.1f}", [make_circular_aperture(root, c, r, use_epoch_20175=use_pm) for c in (5, 16, 18)])
            for r in (2.0, 2.5, 3.0, 3.5, 4.0, 4.5)
        ]
        for ap_lbl, aps in configs_ap:
            t_tmp = copy.deepcopy(tgt)
            t_tmp.calc_depths(tdepth=DEPTH_NOMINAL, all_ap_pixels=aps, dilution_corrected=True)
            r0 = t_tmp.stars.iloc[0]
            r1 = t_tmp.stars.iloc[1]
            npix = [len(a) for a in aps]
            n_act = int(np.sum(t_tmp.stars["tdepth"].values[1:] > 0))
            ap_rows.append({
                "epoch": epoch_lbl,
                "aperture": ap_lbl,
                "npix_C5_C16_C18": str(npix),
                "target_fluxratio": float(r0["fluxratio"]),
                "nbr1_ID": str(r1["ID"]),
                "nbr1_sep_arcsec": float(r1["sep (arcsec)"]),
                "nbr1_Tmag": float(r1["Tmag"]),
                "nbr1_fluxratio": float(r1["fluxratio"]),
                "nbr1_tdepth": float(r1["tdepth"]),
                "n_nearby_active": n_act,
            })
            print(
                f"  {epoch_lbl:15s} {ap_lbl:14s} npix={str(npix):14s} | "
                f"fr0={float(r0['fluxratio']):.8f} | nbr1({r1['ID']}) fr={float(r1['fluxratio']):.3e} "
                f"tdepth={float(r1['tdepth']):.4f} active={n_act}",
                flush=True,
            )
    pd.DataFrame(ap_rows).to_csv(scratch / "pilot_aperture_sweep.csv", index=False)

    base_target.calc_depths(tdepth=DEPTH_NOMINAL, all_ap_pixels=opt_aps, dilution_corrected=True)
    cols = ["ID", "Tmag", "GAIAmag", "mass", "rad", "Teff", "plx", "sep (arcsec)", "PA (E of N)", "fluxratio", "tdepth"]
    print("\n=== TIC stars within 60 arcsec (K2 optimal apertures) ===", flush=True)
    print(base_target.stars[cols].to_string(index=False), flush=True)
    base_target.stars.to_csv(scratch / "pilot_stars_60arcsec.csv", index=False)

    # 2. Pilot 1: parallel=False vs parallel=True at N=20,000 + determinism check
    print("\n=== Pilot 1: parallel=False vs parallel=True (N=20,000, seed=101) ===", flush=True)
    r_seq1 = run_single_triceratops(
        base_target, opt_aps, lc, sigma_flux=lc.sigma_white, N=20000, seed=101,
        parallel=False, run_label="pilot_seq_20k_s101_a"
    )
    r_seq2 = run_single_triceratops(
        base_target, opt_aps, lc, sigma_flux=lc.sigma_white, N=20000, seed=101,
        parallel=False, run_label="pilot_seq_20k_s101_b"
    )
    r_par = run_single_triceratops(
        base_target, opt_aps, lc, sigma_flux=lc.sigma_white, N=20000, seed=101,
        parallel=True, run_label="pilot_par_20k_s101"
    )
    print(
        f"parallel=False (a): FPP={r_seq1['FPP']:.6f} NFPP={r_seq1['NFPP']:.6f} "
        f"dt={r_seq1['elapsed_s']:.2f}s rss={r_seq1['peak_rss_mb']:.1f}MB "
        f"exact_det={r_seq1['FPP'] == r_seq2['FPP']}",
        flush=True,
    )
    print(
        f"parallel=True     : FPP={r_par['FPP']:.6f} NFPP={r_par['NFPP']:.6f} "
        f"dt={r_par['elapsed_s']:.2f}s rss={r_par['peak_rss_mb']:.1f}MB",
        flush=True,
    )

    print("\n=== Full 15-scenario table (pilot N=20k, parallel=False, true TRILEGAL, sig_white) ===", flush=True)
    print(
        r_seq1["probs_df"][["ID", "scenario", "M_s", "R_s", "b", "R_p", "M_EB", "prob", "lnZ"]].to_string(index=False),
        flush=True,
    )

    # 3. Pilot 2: N=100,000 x 3 seeds + background comparison (all parallel=False)
    print("\n=== Pilot 2: N=100,000, parallel=False, 3 seeds + background comparison ===", flush=True)
    rows = []
    for label, bg, n_draws, seed in [
        ("trilegal_true_100k_s1", bg_true, 100000, 1001),
        ("trilegal_true_100k_s2", bg_true, 100000, 1002),
        ("trilegal_true_100k_s3", bg_true, 100000, 1003),
        ("gaia_dr3_100k_s1", bg_gaia, 100000, 1001),
        ("trilegal_bugdeg_100k_s1", bg_bug, 100000, 1001),
    ]:
        r = run_single_triceratops(
            base_target, opt_aps, lc, sigma_flux=lc.sigma_white, N=n_draws, seed=seed,
            parallel=False, bg_csv=bg, run_label=label
        )
        print(
            f"{label:26s}: FPP={r['FPP']:.5f} NFPP={r['NFPP']:.5f} "
            f"(TP={r['P_TP']:.4f} PTP={r['P_PTP']:.4f} DTP={r['P_DTP']:.4f} | "
            f"STP={r['P_STP']:.4f} EB={r['P_EB']:.4f} EBx2={r['P_EBx2P']:.4f} "
            f"PEBx2={r['P_PEBx2P']:.4f} SEBx2={r['P_SEBx2P']:.4f} "
            f"BTP={r['P_BTP']:.4f} BEB={r['P_BEB']:.4f} BEBx2={r['P_BEBx2P']:.4f}) "
            f"dt={r['elapsed_s']:.1f}s rss={r['peak_rss_mb']:.1f}MB",
            flush=True,
        )
        r_clean = {k: v for k, v in r.items() if k not in ("probs_df", "scen_lnZ", "all_lnZ", "stars_df")}
        rows.append(r_clean)

    pd.DataFrame(rows).to_csv(scratch / "pilot_summary.csv", index=False)
    print(f"\nPilot complete. Peak RSS = {peak_rss_mb():.1f} MB", flush=True)


if __name__ == "__main__":
    main()
