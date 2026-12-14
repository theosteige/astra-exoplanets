#!/usr/bin/env python3
"""Propagate exported Gaia DR4 + CFHT 2007.86 joint covariance to simulated companion orbits.

Demonstrates exact Schur-factored likelihood ratio propagation and honestly quantifies:
  1. Pure dynamical long-baseline sensitivity of CFHT 2007.86 (standalone vs Gaia 6p and
     incremental on top of Gaia DR4 5.03-yr epoch astrometry) with f_phot,C = f_phot,G
  2. Dark/compact companion regime (f_phot = q/(1+q))
  3. Unresolved chromatic photocenter shift (f_phot,i != f_phot,G) strictly restricted to
     genuinely unresolved projected separations (rho < 0.25" at both epochs), avoiding
     unphysical extrapolation of the unresolved photocenter approximation at wide angles.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from astrom_core import verify_protocol_lock

ROOT = Path("long211")
RES_DIR = ROOT / "results"


def load_mamajek_mlr(path: Path):
    """Parse Pecaut & Mamajek (2022) Msun -> (M_G, M_Ic) for M dwarfs."""
    ms, mgs, mics = [], [], []
    with open(path, "r") as f:
        header = None
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#SpT"):
                header = s.lstrip("#").split()
                continue
            if s.startswith("#"):
                continue
            parts = s.split()
            if header is None or len(parts) < len(header) - 1:
                continue
            idx_m = header.index("Msun")
            idx_mg = header.index("M_G")
            idx_mv = header.index("Mv")
            idx_vic = header.index("V-Ic")
            try:
                m_val = float(parts[idx_m])
                mg_val = float(parts[idx_mg])
                mv_val = float(parts[idx_mv])
                vic_val = float(parts[idx_vic])
                if 0.075 <= m_val <= 0.70:
                    ms.append(m_val)
                    mgs.append(mg_val)
                    mics.append(mv_val - vic_val)
            except ValueError:
                continue
    order = np.argsort(ms)
    return np.array(ms)[order], np.array(mgs)[order], np.array(mics)[order]


def solve_kepler(M: np.ndarray, e: np.ndarray, n_iter: int = 8) -> np.ndarray:
    E = M + e * np.sin(M) + 0.5 * (e ** 2) * np.sin(2.0 * M)
    for _ in range(n_iter):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        E = E - f / fp
    return E


def main():
    lock = verify_protocol_lock(ROOT)
    mat = np.load(RES_DIR / "joint_covariance_matrices.npz")
    bundle = json.loads((RES_DIR / "joint_covariance_bundle.json").read_text())
    tr = pd.read_csv("astrom211/results/target_transits.csv")

    ms_tab, mg_tab, mic_tab = load_mamajek_mlr(Path("astrom211/data/mamajek_mlr.txt"))
    M1 = 0.323
    PLX_MAS = 12.590340666508022
    MG1 = float(np.interp(M1, ms_tab, mg_tab))
    MIC1 = float(np.interp(M1, ms_tab, mic_tab))

    X_G = mat["X_G"]
    W_G = mat["W_G_diag"]
    Sigma_beta_G_cal = mat["Sigma_beta_G_cal"]
    A_CG = mat["A_CG"]
    d_C = mat["d_C_obs_mas"]
    Sigma_d = mat["Sigma_d_mas2"]
    inv_Sd = np.linalg.inv(Sigma_d)
    chi2_C_null = float(d_C @ inv_Sd @ d_C)

    w_al = tr["w_al"].to_numpy(dtype=float)
    beta_hat = Sigma_beta_G_cal @ ((X_G * W_G[:, None]).T @ w_al)
    r_G = w_al - X_G @ beta_hat
    P_G = X_G @ Sigma_beta_G_cal @ (X_G * W_G[:, None]).T
    I_minus_PG = np.eye(len(tr)) - P_G

    t_G = tr["t_yr"].to_numpy(dtype=float)
    spsi = tr["sin_psi"].to_numpy(dtype=float)
    cpsi = tr["cos_psi"].to_numpy(dtype=float)
    t_C = float(bundle["dt_yr_from_2017_5"])

    rng = np.random.default_rng(211904757)
    N = 20000
    log_a = rng.uniform(math.log10(2.0), math.log10(150.0), size=N)
    a_au = 10.0 ** log_a
    M2 = rng.uniform(0.10, M1, size=N)
    e = rng.uniform(0.0, 0.85, size=N)
    cos_i = rng.uniform(-1.0, 1.0, size=N)
    omega = rng.uniform(0.0, 2.0 * math.pi, size=N)
    Omega = rng.uniform(0.0, 2.0 * math.pi, size=N)
    M0 = rng.uniform(0.0, 2.0 * math.pi, size=N)

    q = M2 / M1
    mg2 = np.interp(M2, ms_tab, mg_tab)
    mic2 = np.interp(M2, ms_tab, mic_tab)
    ell_G = 10.0 ** (-0.4 * (mg2 - MG1))
    ell_i = 10.0 ** (-0.4 * (mic2 - MIC1))
    f_G = np.abs(q / (1.0 + q) - ell_G / (1.0 + ell_G))
    f_i = np.abs(q / (1.0 + q) - ell_i / (1.0 + ell_i))
    f_dark = q / (1.0 + q)

    P_yr = np.sqrt((a_au ** 3) / (M1 + M2))
    n_rad_yr = 2.0 * math.pi / P_yr
    a_rel_mas = a_au * PLX_MAS

    co, so = np.cos(omega), np.sin(omega)
    cO, sO = np.cos(Omega), np.sin(Omega)
    A_u = co * cO - so * sO * cos_i
    B_u = co * sO + so * cO * cos_i
    F_u = -so * cO - co * sO * cos_i
    G_u = -so * sO + co * cO * cos_i

    M_G = M0[:, None] + n_rad_yr[:, None] * t_G[None, :]
    E_G = solve_kepler(M_G, e[:, None])
    X_orb_G = np.cos(E_G) - e[:, None]
    Y_orb_G = np.sqrt(1.0 - e[:, None] ** 2) * np.sin(E_G)
    dDec_u_G = A_u[:, None] * X_orb_G + F_u[:, None] * Y_orb_G
    dRA_u_G = B_u[:, None] * X_orb_G + G_u[:, None] * Y_orb_G
    m_u_G = dRA_u_G * spsi[None, :] + dDec_u_G * cpsi[None, :]
    sep_G_max_as = np.max(np.hypot(dRA_u_G, dDec_u_G), axis=1) * a_rel_mas / 1000.0

    M_C = M0 + n_rad_yr * t_C
    E_C = solve_kepler(M_C, e)
    X_orb_C = np.cos(E_C) - e
    Y_orb_C = np.sqrt(1.0 - e ** 2) * np.sin(E_C)
    dDec_u_C = A_u * X_orb_C + F_u * Y_orb_C
    dRA_u_C = B_u * X_orb_C + G_u * Y_orb_C
    m_u_C = np.column_stack([dRA_u_C, dDec_u_C])
    sep_C_as = np.hypot(dRA_u_C, dDec_u_C) * a_rel_mas / 1000.0

    unres_both = (sep_G_max_as < 0.25) & (sep_C_as < 0.25)

    def eval_regime(f_gaia_arr, f_cfht_arr):
        m_G = m_u_G * (a_rel_mas * f_gaia_arr)[:, None]
        m_C = m_u_C * (a_rel_mas * f_cfht_arr)[:, None]
        m_G_perp = m_G @ I_minus_PG.T
        dchi2_G = np.sum((m_G_perp ** 2) * W_G[None, :], axis=1) - 2.0 * (m_G_perp @ (W_G * r_G))
        m_CG = m_C - (m_G @ A_CG.T)
        diff = d_C[None, :] - m_CG
        dchi2_CG = np.einsum("ij,jk,ik->i", diff, inv_Sd, diff) - chi2_C_null
        return dchi2_G, dchi2_CG, dchi2_G + dchi2_CG

    # 1. Pure dynamical motion (achromatic photocenter f_C = f_G, no bandpass-shift artifact)
    dG_dyn, dCG_dyn, dJ_dyn = eval_regime(f_G, f_G)
    # 2. Dark/compact companion (f_C = f_G = q/(1+q))
    dG_drk, dCG_drk, dJ_drk = eval_regime(f_dark, f_dark)
    # 3. Chromatic photocenter shift (f_C = f_i, f_G = f_G) evaluated ONLY on genuinely unresolved draws (sep < 0.25")
    dG_chr, dCG_chr, dJ_chr = eval_regime(f_G, f_i)

    bins = [(2.0, 5.0), (5.0, 15.0), (15.0, 50.0), (50.0, 150.0)]
    summary_bins = []
    for lo, hi in bins:
        m = (a_au >= lo) & (a_au < hi)
        mh = m & (e >= 0.6)
        mu = m & unres_both
        row = {
            "a_bin_au": f"{lo:.0f}-{hi:.0f}",
            "n_draws": int(m.sum()),
            "frac_unres_lt_0p25as_pct": float(100.0 * np.mean(unres_both[m])),
            "dyn_gaia_excl3sig_pct": float(100.0 * np.mean(dG_dyn[m] > 9.0)),
            "dyn_cfht_alone_excl3sig_pct": float(100.0 * np.mean(dCG_dyn[m] > 9.0)),
            "dyn_joint_excl3sig_pct": float(100.0 * np.mean(dJ_dyn[m] > 9.0)),
            "dyn_delta_excl_pct": float(100.0 * (np.mean(dJ_dyn[m] > 9.0) - np.mean(dG_dyn[m] > 9.0))),
            "dyn_highe_delta_excl_pct": float(100.0 * (np.mean(dJ_dyn[mh] > 9.0) - np.mean(dG_dyn[mh] > 9.0))),
            "dark_gaia_excl3sig_pct": float(100.0 * np.mean(dG_drk[m] > 9.0)),
            "dark_cfht_alone_excl3sig_pct": float(100.0 * np.mean(dCG_drk[m] > 9.0)),
            "dark_joint_excl3sig_pct": float(100.0 * np.mean(dJ_drk[m] > 9.0)),
            "dark_delta_excl_pct": float(100.0 * (np.mean(dJ_drk[m] > 9.0) - np.mean(dG_drk[m] > 9.0))),
            "dark_highe_delta_excl_pct": float(100.0 * (np.mean(dJ_drk[mh] > 9.0) - np.mean(dG_drk[mh] > 9.0))),
            "unres_chrom_delta_excl_pct": float(100.0 * (np.mean(dJ_chr[mu] > 9.0) - np.mean(dG_chr[mu] > 9.0))) if mu.sum() >= 20 else None,
        }
        summary_bins.append(row)

    bandpass_table = []
    for m2v in [0.10, 0.16, 0.22, 0.28, 0.30, 0.323]:
        qv = m2v / M1
        eG = 10.0 ** (-0.4 * (float(np.interp(m2v, ms_tab, mg_tab)) - MG1))
        ei = 10.0 ** (-0.4 * (float(np.interp(m2v, ms_tab, mic_tab)) - MIC1))
        bandpass_table.append({
            "M2_Msun": m2v, "q": qv,
            "ell_G": eG, "ell_Ic": ei,
            "f_phot_G": abs(qv / (1 + qv) - eG / (1 + eG)),
            "f_phot_Ic": abs(qv / (1 + qv) - ei / (1 + ei)),
            "delta_f_G_minus_Ic": abs(qv / (1 + qv) - eG / (1 + eG)) - abs(qv / (1 + qv) - ei / (1 + ei)),
            "f_phot_dark": qv / (1 + qv),
        })

    sig_cfht_1d = 0.5 * (math.sqrt(Sigma_d[0, 0]) + math.sqrt(Sigma_d[1, 1]))
    acc_equiv_cfht = sig_cfht_1d / (0.5 * (t_C ** 2))
    diag = json.loads(Path("astrom211/results/diagnostics_summary.json").read_text())
    acc_gaia_ra = float(diag["target_primary"]["a_ra_err"])
    acc_gaia_dec = float(diag["target_primary"]["a_dec_err"])
    acc_gaia_1d = 0.5 * (acc_gaia_ra + acc_gaia_dec)

    out = {
        "protocol_sha256": lock["protocol_sha256"],
        "n_simulated_orbits": N,
        "acceleration_comparison_mas_yr2": {
            "cfht_2007_86_equiv_1sigma_mas_yr2": acc_equiv_cfht,
            "gaia_dr4_5yr_epoch_1sigma_ra_mas_yr2": acc_gaia_ra,
            "gaia_dr4_5yr_epoch_1sigma_dec_mas_yr2": acc_gaia_dec,
            "ratio_cfht_over_gaia_acc_err": acc_equiv_cfht / acc_gaia_1d,
            "cfht_3sigma_pm_anomaly_equiv_mas_yr": 3.0 * sig_cfht_1d / abs(t_C),
        },
        "bandpass_photocenter_comparison": bandpass_table,
        "bins": summary_bins,
        "caveat_unresolved_vs_resolved": (
            "For projected separations rho >= 0.25\" (a >= 20 au), Gaia AF windows and CFHT 0.46\" PSF "
            "transition out of the unresolved photocenter regime; naive application of (f_phot,i != f_phot,G) "
            "at wide separations produces an unphysical chromatic shift artifact and must NOT be used beyond rho ~ 0.25\"."
        ),
    }
    (RES_DIR / "orbit_power_check.json").write_text(json.dumps(out, indent=2) + "\n")

    print("=== HONEST JOINT GAIA DR4 + CFHT 2007.86 ORBIT PROPAGATION POWER CHECK ===")
    print(f"  Smooth acceleration 1-sigma: CFHT 2007.86 = {acc_equiv_cfht:.4f} mas/yr^2 vs Gaia DR4 5yr = ({acc_gaia_ra:.4f}, {acc_gaia_dec:.4f}) mas/yr^2 ({acc_equiv_cfht/acc_gaia_1d:.1f}x noisier)")
    print(f"  Standalone CFHT 3-sigma PM-anomaly limit over 9.64 yr: {3.0*sig_cfht_1d/abs(t_C):.2f} mas/yr")
    print(pd.DataFrame(summary_bins)[[
        "a_bin_au","frac_unres_lt_0p25as_pct","dyn_gaia_excl3sig_pct","dyn_cfht_alone_excl3sig_pct",
        "dyn_joint_excl3sig_pct","dyn_delta_excl_pct","dark_cfht_alone_excl3sig_pct","dark_delta_excl_pct","unres_chrom_delta_excl_pct"
    ]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
