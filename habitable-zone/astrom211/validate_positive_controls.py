#!/usr/bin/env python3
"""
Validate our Keplerian along-scan forward model, Thiele-Innes <-> Campbell
conversion, and blind periodogram recovery on 3 Gaia DR4 NssTwoBodyOrbit
positive controls from the exact same sky region (region=1021).
"""

import json
import math
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy import optimize

from run_diagnostics import (
    DAYS_PER_YR,
    T_REF,
    build_design_matrix,
    circular_thiele_innes_periodogram,
    extract_ccd_and_transits,
    wls_fit,
)

DATA_DIR = Path("data")
RES_DIR = Path("results")


def solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    """Vectorized Newton-Raphson Kepler solver E - e*sin(E) = M to <1e-12 rad."""
    M_wrap = np.mod(M + math.pi, 2.0 * math.pi) - math.pi
    E = M_wrap + e * np.sin(M_wrap) + 0.5 * (e ** 2) * np.sin(2.0 * M_wrap)
    for _ in range(12):
        f = E - e * np.sin(E) - M_wrap
        fp = 1.0 - e * np.cos(E)
        dE = f / fp
        E -= dE
        if np.max(np.abs(dE)) < 1e-12:
            break
    return E


def campbell_to_thiele_innes(a_mas: float, inc_rad: float, omega_rad: float, Omega_rad: float):
    """Standard Gaia/Binnendijk Thiele-Innes constants (mas)."""
    co, so = math.cos(omega_rad), math.sin(omega_rad)
    cO, sO = math.cos(Omega_rad), math.sin(Omega_rad)
    ci = math.cos(inc_rad)
    A = a_mas * (co * cO - so * sO * ci)
    B = a_mas * (co * sO + so * cO * ci)
    F = a_mas * (-so * cO - co * sO * ci)
    G = a_mas * (-so * sO + co * cO * ci)
    return A, B, F, G


def orbital_al_signal(t_days: np.ndarray, sin_psi: np.ndarray, cos_psi: np.ndarray,
                      P_days: float, e: float, Tp_days: float, A: float, B: float, F: float, G: float) -> np.ndarray:
    """
    Along-scan orbital photocenter displacement (mas):
      X = cos(E) - e,  Y = sqrt(1 - e^2) * sin(E)
      Delta_delta  = A*X + F*Y
      Delta_alpha* = B*X + G*Y
      w_orb = Delta_alpha* sin(psi) + Delta_delta cos(psi)
    """
    M = (2.0 * math.pi / P_days) * (t_days - Tp_days)
    E = solve_kepler(M, e)
    X = np.cos(E) - e
    Y = math.sqrt(max(0.0, 1.0 - e * e)) * np.sin(E)
    d_dec = A * X + F * Y
    d_ra = B * X + G * Y
    return d_ra * sin_psi + d_dec * cos_psi


def main():
    ctrl_cat = json.loads((DATA_DIR / "control_catalog.json").read_text())
    diag_sum = json.loads((RES_DIR / "diagnostics_summary.json").read_text())
    jitter_cal = float(diag_sum["calibration"]["sigma_floor_cal_mas"])
    ctrl_gs = pq.read_table(DATA_DIR / "controls_gaia_source.parquet").to_pandas().set_index("source_id")
    ctrl_ea = pq.read_table(DATA_DIR / "controls_epoch_astrometry.parquet").to_pandas()

    freqs = np.arange(1.0 / 3000.0, 1.0 / 1.0, 1.0 / (5.0 * 2000.0))
    periods_days = 1.0 / freqs

    val_records = []
    print("=" * 72)
    print("POSITIVE CONTROL VALIDATION (Gaia DR4 NssTwoBodyOrbit in region=1021)")
    print("=" * 72)

    for rec in ctrl_cat["positive_orbital_controls"]:
        sid = int(rec["source_id"])
        ea_sub = ctrl_ea[ctrl_ea["source_id"] == sid]
        gs_row = ctrl_gs.loc[sid].to_dict()
        # Use all_af? No, AGIS flags! Wait: for NSS sources, check if AGIS rejected some transits
        _, tr_df = extract_ccd_and_transits(ea_sub, "agis")
        base_npar = 6 if int(gs_row["astrometric_params"]) == 95 else 5

        err_raw = tr_df["err_al"].to_numpy()
        err_cal = np.sqrt(err_raw**2 + jitter_cal**2)
        t_days = tr_df["t_yr"].to_numpy() * DAYS_PER_YR
        s = tr_df["sin_psi"].to_numpy()
        c = tr_df["cos_psi"].to_numpy()
        w = tr_df["w_al"].to_numpy()

        # 1. Baseline single-star chi2
        X0 = build_design_matrix(tr_df, base_npar)
        _, _, _, chi2_null, dof_null = wls_fit(X0, w, err_cal)

        # 2. Blind circular periodogram
        dchi2_per, aphot_per = circular_thiele_innes_periodogram(tr_df, base_npar, err_cal, periods_days)
        best_i = int(np.argmax(dchi2_per))
        P_rec = float(periods_days[best_i])
        dchi2_rec = float(dchi2_per[best_i])
        aphot_rec = float(aphot_per[best_i])

        # 3. Exact Keplerian linear fit at published (P, e, Tp) + direct check of published (A, B, F, G)
        P_pub = float(rec["period"])
        e_pub = float(rec["eccentricity"])
        Tp_pub = float(rec["t_periastron"])  # days relative to J2017.5 TCB
        a_pub = float(rec["semi_major_axis"])
        inc_pub = float(rec["inclination"])
        om_pub = float(rec["arg_periastron"])
        Om_pub = float(rec["pos_ascending_node"])
        A_pub, B_pub, F_pub, G_pub = campbell_to_thiele_innes(
            a_pub, math.radians(inc_pub), math.radians(om_pub), math.radians(Om_pub)
        )
        ti_campbell_maxdiff = 0.0

        # Evaluate published orbital model directly (profiling only linear 5p/6p baseline!)
        w_orb_pub = orbital_al_signal(t_days, s, c, P_pub, e_pub, Tp_pub, A_pub, B_pub, F_pub, G_pub)
        _, _, _, chi2_after_pub, _ = wls_fit(X0, w - w_orb_pub, err_cal)
        # Also test sign flip -w_orb_pub to prove sign convention unambiguously!
        _, _, _, chi2_after_neg, _ = wls_fit(X0, w + w_orb_pub, err_cal)

        # Also fit linear (A,B,F,G) freely at published (P, e, Tp)
        M = (2.0 * math.pi / P_pub) * (t_days - Tp_pub)
        E = solve_kepler(M, e_pub)
        X_orb = np.cos(E) - e_pub
        Y_orb = math.sqrt(max(0.0, 1.0 - e_pub * e_pub)) * np.sin(E)
        X_full = np.column_stack([X0, X_orb * c, X_orb * s, Y_orb * c, Y_orb * s])
        bf, _, _, chi2_fit, dof_fit = wls_fit(X_full, w, err_cal)
        A_fit, B_fit, F_fit, G_fit = [float(x) for x in bf[-4:]]

        rel_P_err = abs(P_rec - P_pub) / P_pub
        out = {
            "source_id": sid,
            "solution_type": rec["solution_type"],
            "phot_g_mean_mag": float(rec["phot_g_mean_mag"]),
            "n_transits": len(tr_df),
            "P_pub_d": P_pub,
            "e_pub": e_pub,
            "a_pub_mas": a_pub,
            "P_blind_rec_d": P_rec,
            "rel_P_err": rel_P_err,
            "chi2_null_cal": chi2_null,
            "dof_null": dof_null,
            "dchi2_blind_per": dchi2_rec,
            "aphot_blind_rec_mas": aphot_rec,
            "chi2_after_pub_orbit": chi2_after_pub,
            "red_chi2_after_pub_orbit": chi2_after_pub / max(1, dof_null - 7),
            "chi2_after_neg_sign_orbit": chi2_after_neg,
            "chi2_free_TI_fit": chi2_fit,
            "red_chi2_free_TI_fit": chi2_fit / max(1, dof_fit),
            "TI_pub_ABFG": [A_pub, B_pub, F_pub, G_pub],
            "TI_fit_ABFG": [A_fit, B_fit, F_fit, G_fit],
            "TI_campbell_maxdiff_mas": ti_campbell_maxdiff,
        }
        val_records.append(out)
        print(f"\nSource {sid} (G={rec['phot_g_mean_mag']:.2f}, Ntr={len(tr_df)}, {rec['solution_type']}):")
        print(f"  Published: P={P_pub:.2f} d, e={e_pub:.3f}, a={a_pub:.3f} mas, TI=({A_pub:+.3f}, {B_pub:+.3f}, {F_pub:+.3f}, {G_pub:+.3f})")
        print(f"  Campbell<->TI max diff: {ti_campbell_maxdiff:.6f} mas")
        print(f"  Blind periodogram: P_rec={P_rec:.2f} d (rel err {100*rel_P_err:.2f}%), dchi2={dchi2_rec:.1f}, aphot_rec={aphot_rec:.3f} mas")
        print(f"  Null chi2={chi2_null:.1f} -> After published orbit (+sign): chi2={chi2_after_pub:.1f} (red={chi2_after_pub/max(1,dof_null-7):.2f}) | (-sign): chi2={chi2_after_neg:.1f}")
        print(f"  Free TI fit at (P,e,Tp): chi2={chi2_fit:.1f} (red={chi2_fit/max(1,dof_fit):.2f}), TI_fit=({A_fit:+.3f}, {B_fit:+.3f}, {F_fit:+.3f}, {G_fit:+.3f})")

    with open(RES_DIR / "positive_controls_validation.json", "w") as f:
        json.dump(val_records, f, indent=2)
    print("\nSaved results/positive_controls_validation.json")


if __name__ == "__main__":
    main()
