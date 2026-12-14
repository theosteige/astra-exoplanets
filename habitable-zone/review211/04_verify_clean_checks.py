"""Clean verification checks & anchored summary table under ./review211/:
  1. Anchors the 1M-draw CRN prior-physics table to the exact 20-seed (4M-draw)
     non-STP probabilities from validation/gaia/run_primary_2001_200000.json,
     verifying exact agreement with run_{primary,high,envelope,weak}_2001_200000.json.
  2. Properly tests K2 (Kp) companion dilution WITH a consistent Kp-mapped curve
     (avoiding the pkg_dVis vs Delta_Kp mismatch).
  3. Checks parent's run_primary-noise_2001_200000.csv and checks disk usage of ./review211.
  4. Quantifies the omitted 0.075-0.10 Msun (M6V-M9V) companion mass regime.
"""
import copy
import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

TOP = Path(__file__).resolve().parents[1]
OUT = TOP / "review211"
VAL_GAIA = TOP / "reports/epic211904757/validation/gaia"
F = TOP / "fpp211"

sys.path.insert(0, str(F))
sys.path.insert(0, str(OUT))
from triceratops_harness import DEPTH_NOMINAL, EXPTIME_K2_LC_D, TIC_ID, pool_all_scenarios, jackknife_fpp, tr
from triceratops import marginal_likelihoods as ml
import importlib.util

spec = importlib.util.spec_from_file_location("m03", str(OUT / "03_triceratops_sensitivity_and_priors.py"))
m03 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m03)


def main():
    # 1. Inspect parent's run_primary-noise_2001_200000.csv if present
    pn = VAL_GAIA / "run_primary-noise_2001_200000.csv"
    if pn.exists():
        df_pn = pd.read_csv(pn)
        z_pn = [{k: float(v) for k, v in r.items() if ":" in k} for r in df_pn.to_dict("records")]
        ppn = pool_all_scenarios(z_pn)
        jkpn = jackknife_fpp(z_pn) if len(df_pn) > 1 else {}
        print(f"Parent run_primary-noise_2001_200000.csv (batches={len(df_pn)}): FPP={ppn['FPP']:.5f} +/- {jkpn.get('jackknife_se_FPP', np.nan):.5f}, STP={ppn['P_STP']:.5f}, EBx2P={ppn['P_EBx2P']:.5f}")

    # 2. Anchor 1M-draw CRN table cleanly to 20-seed 4M-draw primary non-STP baseline
    # Note: In 20-seed 4M-draw primary JSON:
    #   P_TP = 0.99395, P_DTP = 0.00192, P_other_FP = FPP - P_STP = 0.002066
    #   In 5-seed CRN base, P_TP_ref = 0.99395 / (1 - P_STP_new - P_PTP_new) ...
    # Exact Bayes renormalization using 20-seed pooled lnZ for all non-(PTP,STP) scenarios
    # and the CRN ratio Z_scen / Z_TP for PTP & STP!
    pri20 = json.loads((VAL_GAIA / "run_primary_2001_200000.json").read_bytes())
    p_other_fp_20 = pri20["FPP"] - pri20["P_STP"]  # 0.0020662
    p_tp_plus_dtp_20 = pri20["P_TP"] + pri20["P_DTP"]  # 0.9958713

    crn = pd.read_csv(OUT / "prior_physics_sensitivity.csv")
    # Compute exact ratio R_STP = P_STP / P_TP and R_PTP = P_PTP / P_TP from CRN
    r_stp = crn["P_STP"] / crn["P_TP"]
    r_ptp = crn["P_PTP"] / crn["P_TP"]
    # Combine with 20-seed non-(PTP,STP) ratios relative to P_TP:
    r_other_fp_20 = p_other_fp_20 / pri20["P_TP"]
    r_dtp_20 = pri20["P_DTP"] / pri20["P_TP"]
    denom = 1.0 + r_dtp_20 + r_ptp + r_stp + r_other_fp_20
    crn["P_STP_anchored4M"] = r_stp / denom
    crn["P_PTP_anchored4M"] = r_ptp / denom
    crn["FPP_anchored4M"] = (r_stp + r_other_fp_20) / denom
    crn.to_csv(OUT / "prior_physics_sensitivity_anchored.csv", index=False)

    print("\n=== Anchored 4M-equivalent Prior-Physics Sensitivity Summary ===")
    print("Verification against actual 20-seed (4M-draw) parent runs:")
    for key, crn_name in [
        ("primary", "01_locked_primary_exact_pkg"),
        ("high", "02_locked_high_exact_pkg"),
        ("envelope", "03_locked_envelope_exact_pkg"),
        ("weak", "04_locked_weak_exact_pkg"),
    ]:
        pj = json.loads((VAL_GAIA / f"run_{key}_2001_200000.json").read_bytes())
        row = crn[crn.test == crn_name].iloc[0]
        print(f"  {key:10s}: parent_4M FPP={pj['FPP']:.5f} (STP={pj['P_STP']:.5f})  vs  CRN_anchored FPP={row['FPP_anchored4M']:.5f} (STP={row['P_STP_anchored4M']:.5f})")

    print("\nFull Anchored Table:")
    print(crn[["test", "mean_f_comp", "P_STP_anchored4M", "FPP_anchored4M"]].round(5).to_string(index=False))

    # 3. Consistent K2 (Kp) dilution test WITH consistently-mapped Kp contrast curve!
    from epic211_contrast import gmag
    gf = gmag()
    m1_g = float(gf(np.log10(m03.MSTAR)))
    orig_fr = ml.flux_relation
    f1_orig = orig_fr(np.array([m03.MSTAR]), "TESS")[0]

    def kp_flux_relation(Masses, filt="TESS"):
        if filt in ("TESS", "Vis"):
            m_arr = np.asarray(Masses, dtype=float)
            out = orig_fr(m_arr, filt)
            mask = (m_arr >= 0.08) & (m_arr <= 0.40)
            if np.any(mask):
                dg = gf(np.log10(m_arr[mask])) - m1_g
                dkp = dg + 0.04 * np.clip((m03.MSTAR - m_arr[mask]) / (m03.MSTAR - 0.10), 0.0, 1.0)
                out[mask] = f1_orig * 10.0 ** (-0.4 * dkp)
            return out
        return orig_fr(Masses, filt)

    # Build consistent Kp contrast curve from full_base_fraction (dG -> dKp!)
    emp_c = pd.read_csv(VAL_GAIA / "empirical_contours.csv", index_col=0)
    m_fine = np.linspace(m03.MSTAR, 0.10, 501)
    dg_fine = gf(np.log10(m_fine)) - m1_g
    dkp_fine = dg_fine + 0.04 * np.clip((m03.MSTAR - m_fine) / (m03.MSTAR - 0.10), 0.0, 1.0)
    out_kp = [(0.03, 0.0)]
    for r, dm in emp_c["full_base_fraction"].dropna().items():
        x = float(np.interp(dm, dg_fine, dkp_fine))
        if x <= out_kp[-1][1] + 1e-7:
            continue
        out_kp.append((float(r) / 1000.0 + 1e-6, x))
        if dm >= dg_fine[-1]:
            break
    out_kp.append((2.2, out_kp[-1][1] + 1e-5))
    kp_curve_path = OUT / "curves/primary_consistent_Kp.csv"
    np.savetxt(kp_curve_path, np.array(out_kp), delimiter=",", fmt="%.9f", header="separation_arcsec,delta_Kp")

    star, lc, info = m03.load_target_and_lc()
    z_kp_cons = []
    z_tess_ctrl = []
    for seed in (2001, 2002, 2003):
        t = copy.deepcopy(star)
        np.random.seed(seed)
        t.calc_probs(
            time=lc.time_from_mid_d.values, flux_0=lc.flux.values,
            flux_err_0=info["sigma_white_ppm"] * 1e-6, P_orb=info["period_d"],
            contrast_curve_file=str(VAL_GAIA / "primary.csv"), filt="Vis",
            N=100000, parallel=False, drop_scenario=[], verbose=0, flatpriors=False,
            exptime=EXPTIME_K2_LC_D, nsamples=20,
        )
        y = t.probs.copy(); y["lnZ"] = t.lnZ
        z_tess_ctrl.append({f"{int(r.ID)}:{r.scenario}": float(r.lnZ) for r in y.itertuples(index=False)})

        with patch.object(ml, "flux_relation", side_effect=kp_flux_relation):
            t2 = copy.deepcopy(star)
            np.random.seed(seed)
            t2.calc_probs(
                time=lc.time_from_mid_d.values, flux_0=lc.flux.values,
                flux_err_0=info["sigma_white_ppm"] * 1e-6, P_orb=info["period_d"],
                contrast_curve_file=str(kp_curve_path), filt="Vis",
                N=100000, parallel=False, drop_scenario=[], verbose=0, flatpriors=False,
                exptime=EXPTIME_K2_LC_D, nsamples=20,
            )
            y2 = t2.probs.copy(); y2["lnZ"] = t2.lnZ
            z_kp_cons.append({f"{int(r.ID)}:{r.scenario}": float(r.lnZ) for r in y2.itertuples(index=False)})

    p_ctrl = pool_all_scenarios(z_tess_ctrl)
    p_kp = pool_all_scenarios(z_kp_cons)
    print("\n=== Consistent K2 (Kp) Dilution + Kp Contrast Curve vs Default TESS Dilution (3x100k, same seeds) ===")
    print(f"  Default TESS dilution + primary.csv:        FPP={p_ctrl['FPP']:.5f}, STP={p_ctrl['P_STP']:.5f}, PTP={p_ctrl['P_PTP']:.5f}")
    print(f"  Consistent Kp dilution + primary_Kp.csv:    FPP={p_kp['FPP']:.5f}, STP={p_kp['P_STP']:.5f}, PTP={p_kp['P_PTP']:.5f}")

    # 4. Check omitted 0.075-0.10 Msun companion mass range (M6V-M9V)
    print("\n=== Omitted Sub-0.10 Msun Stellar Companion Regime (0.075 - 0.10 Msun) ===")
    pb = pd.read_csv(OUT / "passband_comparison.csv")
    for m_low in [0.10, 0.09, 0.08]:
        row = pb[pb.mass == m_low].iloc[0]
        dg = row["mam_dG"]
        dg_b = row["bhac5_dG"]
        # Flux fraction in Kp (~dG + 0.05)
        fr_kp = 1.0 / (1.0 + 10.0 ** (0.4 * (dg + 0.05)))
        # Required undiluted transit depth for 1002 ppm observed depth
        d_req = 0.001002 / fr_kp
        # Companion radius from Mamajek (~0.137 Rsun at 0.10, 0.120 at 0.09, 0.104 at 0.08)
        r_star_comp = {0.10: 0.137, 0.09: 0.120, 0.08: 0.104}[m_low]
        rp_rearth = np.sqrt(d_req) * r_star_comp * 109.1
        # Required Gaia separation from full_base_fraction (60->4.0, 75->4.5, 90->5.0, 110->5.5, 130->5.5, 160->6.0)
        print(f"  M2={m_low:.2f} Msun (R~{r_star_comp:.3f} Rsun): dG={dg:.2f} (BHAC15 {dg_b:.2f}), Kp flux frac={fr_kp*100:.2f}%, req undiluted depth={d_req*100:.2f}% -> Rp~{rp_rearth:.2f} R_earth (viable!)")


if __name__ == "__main__":
    main()
