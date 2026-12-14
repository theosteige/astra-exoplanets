"""Fast pilot benchmark and sanity check for genuine TRICERATOPS (mission='K2')
on EPIC 212609826 / TIC 178927572.

Checks:
1. Local K2 TPF apertures & TIC 60-arcsec dilution table (`calc_depths`).
2. `parallel=False` vs `parallel=True` (single-threaded Numba/BLAS) runtime & RSS.
3. Exact seed determinism and pilot MC scatter across 3 seeds at N=20,000 and N=100,000.
4. Background population comparison: true-pointing TRILEGAL vs Gaia DR3 (sensitivity)
   vs upstream buggy-RA-deg TRILEGAL (diagnostic).
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from k2_inputs import DEPTH_NOMINAL, EXPTIME_K2_LC_D, prepare_folded_transit_lc
from triceratops_harness import build_k2_target, file_sha256, peak_rss_mb, run_single_triceratops


def main() -> None:
    scratch = Path(__file__).resolve().parent
    root = scratch.parent

    bg_true = scratch / "212609826_TRILEGAL.csv"
    bg_gaia = scratch / "212609826_gaia_background.csv"
    bg_bug = scratch / "212609826_TRILEGAL_unmodified_deg_bug.csv"

    for p in (bg_true, bg_gaia, bg_bug):
        if not p.exists():
            raise FileNotFoundError(f"Missing expected background file: {p}")

    # Prepare nominal exploratory C6+C17 PDC light curve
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

    # Build genuine TRICERATOPS K2 target using local C6+C17 TPFs
    base_target, opt_aps, tpf_meta = build_k2_target(
        root=root,
        scratch_dir=scratch,
        bg_csv=bg_true,
        campaigns=(6, 17),
        search_radius_pix=15,  # 60 arcsec
    )

    # Save star table after calc_depths
    base_target.calc_depths(
        tdepth=DEPTH_NOMINAL, all_ap_pixels=opt_aps, dilution_corrected=True
    )
    print("=== TIC stars within 60 arcsec (after calc_depths on actual C6/C17 apertures) ===", flush=True)
    cols = ["ID", "Tmag", "GAIAmag", "mass", "rad", "Teff", "plx", "sep (arcsec)", "PA (E of N)", "fluxratio", "tdepth"]
    print(base_target.stars[cols].to_string(index=False), flush=True)
    base_target.stars.to_csv(scratch / "pilot_stars_60arcsec.csv", index=False)

    # Test 1: parallel=False vs parallel=True at N=20,000
    print("\n=== Pilot 1: parallel=False vs parallel=True (N=20,000, seed=101) ===", flush=True)
    r_seq = run_single_triceratops(
        base_target, opt_aps, lc, sigma_flux=lc.sigma_white, N=20000, seed=101,
        parallel=False, run_label="pilot_seq_20k_s101"
    )
    print(f"parallel=False: FPP={r_seq['FPP']:.5f} NFPP={r_seq['NFPP']:.5f} dt={r_seq['elapsed_s']:.2f}s rss={r_seq['peak_rss_mb']:.1f}MB", flush=True)

    r_par1 = run_single_triceratops(
        base_target, opt_aps, lc, sigma_flux=lc.sigma_white, N=20000, seed=101,
        parallel=True, run_label="pilot_par_20k_s101_a"
    )
    print(f"parallel=True (a): FPP={r_par1['FPP']:.5f} NFPP={r_par1['NFPP']:.5f} dt={r_par1['elapsed_s']:.2f}s rss={r_par1['peak_rss_mb']:.1f}MB", flush=True)

    r_par2 = run_single_triceratops(
        base_target, opt_aps, lc, sigma_flux=lc.sigma_white, N=20000, seed=101,
        parallel=True, run_label="pilot_par_20k_s101_b"
    )
    print(f"parallel=True (b, determinism check): FPP={r_par2['FPP']:.5f} exact_match={r_par1['FPP'] == r_par2['FPP']}", flush=True)

    # Print full 15-scenario breakdown for r_par1
    print("\n=== Full 15-scenario table (pilot N=20k, TRILEGAL true pointing, sig_white) ===", flush=True)
    print(r_par1["probs_df"][["ID", "scenario", "M_s", "R_s", "b", "R_p", "M_EB", "prob", "lnZ"]].to_string(index=False), flush=True)

    # Test 2: N=100,000 timing & RSS + 3 seeds + background comparison
    print("\n=== Pilot 2: N=100,000 timing, 3 seeds, and background comparison ===", flush=True)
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
            parallel=True, bg_csv=bg, run_label=label
        )
        print(
            f"{label:26s}: FPP={r['FPP']:.5f} (TP={r['P_TP']:.4f} PTP={r['P_PTP']:.4f} DTP={r['P_DTP']:.4f} | "
            f"EB={r['P_EB']:.4f} EBx2={r['P_EBx2P']:.4f} PEB={r['P_PEB']:.4f} STP={r['P_STP']:.4f} "
            f"SEB={r['P_SEB']:.4f} BTP={r['P_BTP']:.4f} BEB={r['P_BEB']:.4f} BEBx2={r['P_BEBx2P']:.4f}) "
            f"dt={r['elapsed_s']:.2f}s rss={r['peak_rss_mb']:.1f}MB",
            flush=True,
        )
        r_clean = {k: v for k, v in r.items() if k not in ("probs_df", "scen_lnZ")}
        rows.append(r_clean)

    pd.DataFrame(rows).to_csv(scratch / "pilot_summary.csv", index=False)
    print(f"\nPilot complete. Peak RSS = {peak_rss_mb():.1f} MB", flush=True)


if __name__ == "__main__":
    main()
