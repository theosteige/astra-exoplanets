#!/usr/bin/env python3
"""
Physical along-scan Gaia DR4 EPOCH_ASTROMETRY companion exclusion engine
for EPIC 211904757 (source_id 660995883467817472).

Features:
- Real Gaia DR4 target cadence (47 AGIS-used FoV transits, 2014.898 - 2019.931)
- Exact Keplerian 3D orbital projection onto real scan angles psi_k
- Exact analytical profiling of the full 6p (and 5p) astrometric baseline X
  via Delta_chi2(theta) = m_perp^T W m_perp - 2 r_0^T W m_perp
- Physical M-dwarf Gaia G-band Mass-Luminosity Relation (Pecaut & Mamajek 2022)
  with exact photocenter blindness f_phot = |q/(1+q) - l_G/(1+l_G)|
- Full sensitivity suite:
    * Noise models: calibrated (primary), raw_formal, conservative_p90, 5p_calibrated
    * Photocenter models: unresolved_mlr (primary), psf_transition_mlr,
      mlr_fainter_03, mlr_brighter_03, dark_companion, photometry_conserving
    * Primary mass brackets: M1 = 0.323 (nominal), 0.29, 0.36 Msun
- Deliverables:
    1) results/exclusion_grid_aqe.parquet  (45 x 18 x 5 structured grid, 200 orient/cell)
    2) results/per_draw_exclusion_100k.parquet  (100,000 reproducible MC draws for joint integration)
    3) results/exclusion_sensitivity.json  (summary curves & sensitivity brackets)
"""

import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy import interpolate, optimize

from run_diagnostics import DAYS_PER_YR, build_design_matrix, wls_fit

DATA_DIR = Path("data")
RES_DIR = Path("results")

M1_NOM = 0.323  # Msun from frozen prediction.json
M2_MIN = 0.100
M2_MAX = 0.323
A_MIN = 0.015
A_MAX = 300.0
RHO_WIN_START_MAS = 250.0  # Inside ~250 mas (4.2 AL pix), companion stays inside primary AF window; exact twin symmetry preserved
RHO_WIN_END_MAS = 700.0    # Outside ~700 mas (~12 AL pix window), companion is completely outside primary window -> pure primary reflex


def load_mamajek_mlr(path: Path):
    """Parse Pecaut & Mamajek (2022) M_G vs Msun for M dwarfs and build monotone spline."""
    masses, mgs, bprps = [], [], []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 31:
                continue
            spt = parts[0]
            if not (spt.startswith("K") or spt.startswith("M")):
                continue
            mg_s = parts[13]
            bprp_s = parts[11]
            m_s = parts[30]
            if "..." in (mg_s, m_s) or ".." in (mg_s, m_s):
                continue
            try:
                m = float(m_s)
                mg = float(mg_s)
                bprp = float(bprp_s) if ".." not in bprp_s else np.nan
            except ValueError:
                continue
            if 0.075 <= m <= 0.70:
                masses.append(m)
                mgs.append(mg)
                bprps.append(bprp)
    arr = np.array(sorted(zip(masses, mgs, bprps), key=lambda x: x[0]))
    # Ensure strictly increasing mass (deduplicate if needed)
    u_m, idx = np.unique(arr[:, 0], return_index=True)
    arr = arr[idx]
    interp_mg = interpolate.PchipInterpolator(np.log10(arr[:, 0]), arr[:, 1])
    return arr, interp_mg


def mg_from_mass(m_msun, interp_mg):
    m_clip = np.clip(m_msun, 0.078, 0.65)
    return interp_mg(np.log10(m_clip))


def photocenter_factor_unresolved(m1, m2, interp_mg, dmg_shift: float = 0.0):
    """
    Exact unresolved photocenter shift factor:
      f_phot = |q/(1+q) - l_G/(1+l_G)|
    where l_G = 10^(-0.4 * (M_G(m2) + dmg_shift - M_G(m1))).
    """
    q = m2 / m1
    mg1 = mg_from_mass(m1, interp_mg)
    mg2 = mg_from_mass(m2, interp_mg) + dmg_shift
    l_g = 10.0 ** (-0.4 * (mg2 - mg1))
    # Cap l_g <= 1 when m2 <= m1 and dmg_shift == 0
    f_phot = np.abs(q / (1.0 + q) - l_g / (1.0 + l_g))
    return f_phot, l_g


def solve_photometry_conserving_masses(q_arr, mg_obs, interp_mg):
    """For each mass ratio q <= 1, find primary mass M1' such that L_G(M1') + L_G(q M1') = L_G,obs."""
    m1_sol = np.zeros_like(q_arr, dtype=np.float64)
    for i, q in enumerate(q_arr):
        def f_root(logm1):
            m1 = 10.0 ** logm1
            m2 = q * m1
            mg1 = float(mg_from_mass(m1, interp_mg))
            mg2 = float(mg_from_mass(m2, interp_mg))
            mg_tot = -2.5 * math.log10(10.0 ** (-0.4 * mg1) + 10.0 ** (-0.4 * mg2))
            return mg_tot - mg_obs
        m1_sol[i] = 10.0 ** optimize.brentq(f_root, math.log10(0.09), math.log10(0.60), xtol=1e-6)
    return m1_sol


def solve_kepler_batch(M: np.ndarray, e: np.ndarray) -> np.ndarray:
    """
    Vectorized Kepler solver for M of shape (N_orb, N_t) and e scalar or shape (N_orb, 1).
    Converges to < 1e-11 rad for e <= 0.95.
    """
    M_w = np.mod(M + math.pi, 2.0 * math.pi) - math.pi
    # Good initial guess even at high e
    E = M_w + 0.85 * e * np.sign(np.sin(M_w))
    for _ in range(10):
        sE = np.sin(E)
        cE = np.cos(E)
        f = E - e * sE - M_w
        fp = 1.0 - e * cE
        fpp = e * sE
        # Halley's method (cubic convergence!)
        dE = f / (fp - 0.5 * f * fpp / fp)
        E -= dE
        if np.max(np.abs(dE)) < 1e-11:
            break
    return E


class ProjectedLikelihoodEngine:
    """Precomputed orthogonal projection operator for exact 5p/6p-profiled orbital Delta_chi2."""

    def __init__(self, tr_df: pd.DataFrame, err_vec: np.ndarray, base_npar: int = 6):
        self.t_days = tr_df["t_yr"].to_numpy(dtype=np.float64) * DAYS_PER_YR
        self.sin_psi = tr_df["sin_psi"].to_numpy(dtype=np.float64)
        self.cos_psi = tr_df["cos_psi"].to_numpy(dtype=np.float64)
        self.err = np.asarray(err_vec, dtype=np.float64)
        self.inv_e = 1.0 / self.err

        X0 = build_design_matrix(tr_df, base_npar)
        w = tr_df["w_al"].to_numpy(dtype=np.float64)
        Xw = X0 * self.inv_e[:, None]
        yw = w * self.inv_e
        # Orthonormal basis Q0 of weighted baseline subspace
        self.Q0, _ = np.linalg.qr(Xw, mode="reduced")
        # Whitened baseline residual vector rw = (I - Q0 Q0^T) yw
        self.rw = yw - self.Q0 @ (self.Q0.T @ yw)
        self.chi2_null = float(np.sum(self.rw ** 2))
        self.n_tr = len(self.t_days)

    def unit_orbit_projections(self, P_days, e, cos_i, omega, Omega, M0):
        """
        Compute unit-semimajor-axis (alpha_phot = 1 mas) projected quadratic & linear terms
        Q = ||u_perp||^2 and L = rw . u_perp for a batch of N orbits!
        Inputs can be 1D arrays of shape (N,) (or scalars for P_days, e).
        Returns Q (N,), L (N,), mean_rho_unit (N,) [time-averaged sky separation / a_rel].
        """
        P_arr = np.atleast_1d(np.asarray(P_days, dtype=np.float64))[:, None]
        e_arr = np.atleast_1d(np.asarray(e, dtype=np.float64))[:, None]
        ci = np.asarray(cos_i, dtype=np.float64)[:, None]
        co = np.cos(omega)[:, None]
        so = np.sin(omega)[:, None]
        cO = np.cos(Omega)[:, None]
        sO = np.sin(Omega)[:, None]
        M0_arr = np.asarray(M0, dtype=np.float64)[:, None]

        # Thiele-Innes for unit semimajor axis (1 mas)
        A = co * cO - so * sO * ci
        B = co * sO + so * cO * ci
        F = -so * cO - co * sO * ci
        G = -so * sO + co * cO * ci

        M = M0_arr + (2.0 * math.pi / P_arr) * self.t_days[None, :]
        E = solve_kepler_batch(M, e_arr)
        X = np.cos(E) - e_arr
        Y = np.sqrt(np.maximum(0.0, 1.0 - e_arr * e_arr)) * np.sin(E)

        d_dec = A * X + F * Y  # (N, N_tr)
        d_ra = B * X + G * Y   # (N, N_tr)
        # Unit-semimajor-axis along-scan signal (N, N_tr)
        u = d_ra * self.sin_psi[None, :] + d_dec * self.cos_psi[None, :]
        # Whitened signal (N, N_tr)
        uw = u * self.inv_e[None, :]
        # Project orthogonal to baseline Q0: u_perp = uw - (uw @ Q0) @ Q0.T
        u_perp = uw - (uw @ self.Q0) @ self.Q0.T

        Q = np.sum(u_perp * u_perp, axis=1)
        L = u_perp @ self.rw
        # Mean instantaneous sky-plane separation in units of a_rel (for PSF blending transition)
        mean_rho_unit = np.mean(np.hypot(d_ra, d_dec), axis=1)
        return Q, L, mean_rho_unit


def psf_transition_f_phot(q, l_g, rho_mas):
    """
    Physical Gaia G>13 AF-window (12 AL pixels = +/-354 mas) centroid transition:
    - For rho <= 250 mas (a <= ~20 au): exact unresolved photocenter l_eff = l_g
      (strictly preserves 1<->2 exchange symmetry and exact photocenter blindness for q=1 twins!).
    - Over rho in [250, 700] mas (20-55 au): smooth raised-cosine taper of window flux blending
      as companion exits Gaia's 1D AL window.
    - For rho >= 700 mas (>55 au): companion outside primary AF window -> l_eff = 0,
      so primary centroid tracks pure barycentric reflex q/(1+q).
    """
    x = np.clip((rho_mas - RHO_WIN_START_MAS) / (RHO_WIN_END_MAS - RHO_WIN_START_MAS), 0.0, 1.0)
    blend_weight = 0.5 * (1.0 + np.cos(math.pi * x))
    l_eff = l_g * blend_weight
    return np.abs(q / (1.0 + q) - l_eff / (1.0 + l_eff))


def main():
    t0 = time.time()
    target_gs = json.loads((DATA_DIR / "target_gaia_source.json").read_text())
    diag_sum = json.loads((RES_DIR / "diagnostics_summary.json").read_text())
    tr_df = pd.read_csv(RES_DIR / "target_transits.csv")

    plx_mas = float(target_gs["parallax"])
    g_mag = float(target_gs["phot_g_mean_mag"])
    mg_obs = g_mag + 5.0 * math.log10(plx_mas / 100.0)
    d_pc = 1000.0 / plx_mas
    print(f"Target parallax={plx_mas:.5f} mas (d={d_pc:.2f} pc), G={g_mag:.4f}, M_G={mg_obs:.4f}")

    mlr_arr, interp_mg = load_mamajek_mlr(DATA_DIR / "mamajek_mlr.txt")
    print(f"Loaded Pecaut & Mamajek (2022) MLR: {len(mlr_arr)} M/K dwarf anchor points")
    print(f"  MLR check at M1=0.323 Msun -> M_G={float(mg_from_mass(0.323, interp_mg)):.3f} (obs M_G={mg_obs:.3f})")
    for m2_chk in [0.10, 0.15, 0.20, 0.25, 0.30, 0.315, 0.323]:
        fp, lg = photocenter_factor_unresolved(M1_NOM, m2_chk, interp_mg)
        print(f"  M2={m2_chk:.3f} (q={m2_chk/M1_NOM:.3f}): M_G2={float(mg_from_mass(m2_chk, interp_mg)):.2f}, l_G={float(lg):.4f}, f_phot={float(fp):.4f}")

    # Build likelihood engines for all noise/baseline variants
    eng_cal = ProjectedLikelihoodEngine(tr_df, tr_df["err_cal_mas"].to_numpy(), base_npar=6)
    eng_raw = ProjectedLikelihoodEngine(tr_df, tr_df["err_al"].to_numpy(), base_npar=6)
    eng_p90 = ProjectedLikelihoodEngine(tr_df, tr_df["err_p90_mas"].to_numpy(), base_npar=6)
    eng_5p  = ProjectedLikelihoodEngine(tr_df, tr_df["err_cal_mas"].to_numpy(), base_npar=5)

    # Empirical 95% / 99% clean control periodogram threshold for reference
    dchi2_emp_p95 = float(diag_sum["calibration"]["clean_per_max_dchi2_p95"])

    # =========================================================================
    # PART 1: STRUCTURED 3D GRID OVER (a, q, e) WITH 200 ISOTROPIC ORIENTATIONS
    # =========================================================================
    a_grid = np.unique(np.concatenate([
        np.geomspace(A_MIN, A_MAX, 43),
        np.array([0.1232, 1.0, 10.0, 50.0, 100.0])  # include K2 period (~0.123 au) & clean round marks
    ]))
    # Keep 45 cleanly sorted points spanning [0.015, 300]
    a_grid = np.geomspace(A_MIN, A_MAX, 45)
    m2_grid = np.array([
        0.100, 0.120, 0.140, 0.160, 0.180, 0.200, 0.220, 0.240,
        0.260, 0.280, 0.290, 0.300, 0.305, 0.310, 0.315, 0.319, 0.321, 0.323
    ])
    q_grid = m2_grid / M1_NOM
    e_grid = np.array([0.0, 0.2, 0.4, 0.6, 0.8])
    n_orient = 200

    # Pre-draw deterministic isotropic orientations (reused cleanly across cells or seeded per cell)
    rng_grid = np.random.default_rng(211904757)
    grid_rows = []
    print(f"\nRunning structured 3D grid: {len(a_grid)} a x {len(m2_grid)} m2 x {len(e_grid)} e x {n_orient} orient = {len(a_grid)*len(m2_grid)*len(e_grid)*n_orient:,} orbits...")

    for ia, a_au in enumerate(a_grid):
        alpha_rel = a_au * plx_mas
        for im, m2 in enumerate(m2_grid):
            q = float(m2 / M1_NOM)
            P_yr = math.sqrt((a_au ** 3) / (M1_NOM + m2))
            P_days = P_yr * DAYS_PER_YR
            f_unres, l_g = photocenter_factor_unresolved(M1_NOM, m2, interp_mg, 0.0)
            f_faint, _ = photocenter_factor_unresolved(M1_NOM, m2, interp_mg, +0.30)
            f_bright, _ = photocenter_factor_unresolved(M1_NOM, m2, interp_mg, -0.30)
            f_dark = q / (1.0 + q)
            alpha_unres = float(f_unres * alpha_rel)
            alpha_faint = float(f_faint * alpha_rel)
            alpha_bright = float(f_bright * alpha_rel)
            alpha_dark = float(f_dark * alpha_rel)

            for ie, ecc in enumerate(e_grid):
                cos_i = rng_grid.uniform(-1.0, 1.0, n_orient)
                omega = rng_grid.uniform(0.0, 2.0 * math.pi, n_orient)
                Omega = rng_grid.uniform(0.0, 2.0 * math.pi, n_orient)
                M0 = rng_grid.uniform(0.0, 2.0 * math.pi, n_orient)

                Q_cal, L_cal, rho_u = eng_cal.unit_orbit_projections(P_days, ecc, cos_i, omega, Omega, M0)
                Q_p90, L_p90, _ = eng_p90.unit_orbit_projections(P_days, ecc, cos_i, omega, Omega, M0)
                Q_raw, L_raw, _ = eng_raw.unit_orbit_projections(P_days, ecc, cos_i, omega, Omega, M0)

                rho_mas = rho_u * alpha_rel
                f_psf = psf_transition_f_phot(q, float(l_g), rho_mas)
                alpha_psf = f_psf * alpha_rel

                dc_cal = (alpha_unres ** 2) * Q_cal - 2.0 * alpha_unres * L_cal
                dc_psf = (alpha_psf ** 2) * Q_cal - 2.0 * alpha_psf * L_cal
                dc_dark = (alpha_dark ** 2) * Q_cal - 2.0 * alpha_dark * L_cal
                dc_faint = (alpha_faint ** 2) * Q_cal - 2.0 * alpha_faint * L_cal
                dc_bright = (alpha_bright ** 2) * Q_cal - 2.0 * alpha_bright * L_cal
                dc_raw = (alpha_unres ** 2) * Q_raw - 2.0 * alpha_unres * L_raw
                dc_p90 = (alpha_unres ** 2) * Q_p90 - 2.0 * alpha_unres * L_p90

                # Numerically safe Bayes factor <exp(-0.5 * dchi2)>
                bf_cal = float(np.mean(np.exp(-0.5 * np.clip(dc_cal, -50.0, 700.0))))
                bf_psf = float(np.mean(np.exp(-0.5 * np.clip(dc_psf, -50.0, 700.0))))
                bf_dark = float(np.mean(np.exp(-0.5 * np.clip(dc_dark, -50.0, 700.0))))

                grid_rows.append({
                    "a_au": float(a_au),
                    "m2_msun": float(m2),
                    "q": q,
                    "e": float(ecc),
                    "period_days": float(P_days),
                    "alpha_rel_mas": float(alpha_rel),
                    "f_phot_unres": float(f_unres),
                    "alpha_phot_unres_mas": alpha_unres,
                    "alpha_phot_psf_med_mas": float(np.median(alpha_psf)),
                    "frac_excl_2sig_cal": float(np.mean(dc_cal > 4.0)),
                    "frac_excl_3sig_cal": float(np.mean(dc_cal > 9.0)),
                    "frac_excl_4sig_cal": float(np.mean(dc_cal > 16.0)),
                    "frac_excl_3sig_psf": float(np.mean(dc_psf > 9.0)),
                    "frac_excl_3sig_dark": float(np.mean(dc_dark > 9.0)),
                    "frac_excl_3sig_mlr_faint": float(np.mean(dc_faint > 9.0)),
                    "frac_excl_3sig_mlr_bright": float(np.mean(dc_bright > 9.0)),
                    "frac_excl_3sig_raw": float(np.mean(dc_raw > 9.0)),
                    "frac_excl_3sig_p90": float(np.mean(dc_p90 > 9.0)),
                    "bf_cal_unres": bf_cal,
                    "bf_cal_psf": bf_psf,
                    "bf_cal_dark": bf_dark,
                    "dchi2_med_cal": float(np.median(dc_cal)),
                    "dchi2_p10_cal": float(np.percentile(dc_cal, 10)),
                    "dchi2_p90_cal": float(np.percentile(dc_cal, 90)),
                })

    grid_df = pd.DataFrame(grid_rows)
    grid_df.to_parquet(RES_DIR / "exclusion_grid_aqe.parquet", index=False)
    print(f"Completed 3D grid ({len(grid_df)} cells) in {time.time() - t0:.1f}s -> results/exclusion_grid_aqe.parquet")

    # =========================================================================
    # PART 2: COMPACT REPRODUCIBLE 100,000-DRAW PER-DRAW TABLE FOR INTEGRATION
    # =========================================================================
    t1 = time.time()
    N_MC = 100_000
    rng_mc = np.random.default_rng(660995883467817472 % (2**32))
    a_mc = 10.0 ** rng_mc.uniform(math.log10(A_MIN), math.log10(A_MAX), N_MC)
    m2_mc = rng_mc.uniform(M2_MIN, M2_MAX, N_MC)
    q_mc = m2_mc / M1_NOM
    # Uniform eccentricity U[0, 0.90] so downstream can reweight to any prior (circular, Kipping, thermal)
    e_mc = rng_mc.uniform(0.0, 0.90, N_MC)
    cos_i_mc = rng_mc.uniform(-1.0, 1.0, N_MC)
    omega_mc = rng_mc.uniform(0.0, 2.0 * math.pi, N_MC)
    Omega_mc = rng_mc.uniform(0.0, 2.0 * math.pi, N_MC)
    M0_mc = rng_mc.uniform(0.0, 2.0 * math.pi, N_MC)

    P_mc = np.sqrt((a_mc ** 3) / (M1_NOM + m2_mc)) * DAYS_PER_YR
    alpha_rel_mc = a_mc * plx_mas
    f_unres_mc, l_g_mc = photocenter_factor_unresolved(M1_NOM, m2_mc, interp_mg, 0.0)
    f_dark_mc = q_mc / (1.0 + q_mc)

    # Evaluate in chunks of 5,000 to keep RSS well under 250 MB!
    dc_cal_unres = np.zeros(N_MC, dtype=np.float64)
    dc_cal_psf = np.zeros(N_MC, dtype=np.float64)
    dc_cal_dark = np.zeros(N_MC, dtype=np.float64)
    dc_raw_unres = np.zeros(N_MC, dtype=np.float64)
    dc_p90_unres = np.zeros(N_MC, dtype=np.float64)
    dc_5p_unres = np.zeros(N_MC, dtype=np.float64)
    alpha_psf_mc = np.zeros(N_MC, dtype=np.float64)
    rho_mean_mc = np.zeros(N_MC, dtype=np.float64)

    chunk = 5000
    for start in range(0, N_MC, chunk):
        end = min(N_MC, start + chunk)
        sl = slice(start, end)
        Q_c, L_c, rho_u = eng_cal.unit_orbit_projections(P_mc[sl], e_mc[sl], cos_i_mc[sl], omega_mc[sl], Omega_mc[sl], M0_mc[sl])
        Q_r, L_r, _ = eng_raw.unit_orbit_projections(P_mc[sl], e_mc[sl], cos_i_mc[sl], omega_mc[sl], Omega_mc[sl], M0_mc[sl])
        Q_p, L_p, _ = eng_p90.unit_orbit_projections(P_mc[sl], e_mc[sl], cos_i_mc[sl], omega_mc[sl], Omega_mc[sl], M0_mc[sl])
        Q_5, L_5, _ = eng_5p.unit_orbit_projections(P_mc[sl], e_mc[sl], cos_i_mc[sl], omega_mc[sl], Omega_mc[sl], M0_mc[sl])

        a_u = f_unres_mc[sl] * alpha_rel_mc[sl]
        a_d = f_dark_mc[sl] * alpha_rel_mc[sl]
        rho_m = rho_u * alpha_rel_mc[sl]
        f_p = psf_transition_f_phot(q_mc[sl], l_g_mc[sl], rho_m)
        a_p = f_p * alpha_rel_mc[sl]

        rho_mean_mc[sl] = rho_m
        alpha_psf_mc[sl] = a_p
        dc_cal_unres[sl] = (a_u ** 2) * Q_c - 2.0 * a_u * L_c
        dc_cal_psf[sl] = (a_p ** 2) * Q_c - 2.0 * a_p * L_c
        dc_cal_dark[sl] = (a_d ** 2) * Q_c - 2.0 * a_d * L_c
        dc_raw_unres[sl] = (a_u ** 2) * Q_r - 2.0 * a_u * L_r
        dc_p90_unres[sl] = (a_u ** 2) * Q_p - 2.0 * a_u * L_p
        dc_5p_unres[sl] = (a_u ** 2) * Q_5 - 2.0 * a_u * L_5

    # Compact float32 table for direct downstream integration
    mc_tbl = pa.table({
        "draw_id": pa.array(np.arange(N_MC, dtype=np.int32)),
        "a_au": pa.array(a_mc.astype(np.float32)),
        "m2_msun": pa.array(m2_mc.astype(np.float32)),
        "q": pa.array(q_mc.astype(np.float32)),
        "e": pa.array(e_mc.astype(np.float32)),
        "cos_i": pa.array(cos_i_mc.astype(np.float32)),
        "omega_rad": pa.array(omega_mc.astype(np.float32)),
        "Omega_rad": pa.array(Omega_mc.astype(np.float32)),
        "M0_rad": pa.array(M0_mc.astype(np.float32)),
        "period_days": pa.array(P_mc.astype(np.float32)),
        "rho_mean_mas": pa.array(rho_mean_mc.astype(np.float32)),
        "f_phot_unres": pa.array(f_unres_mc.astype(np.float32)),
        "alpha_phot_unres_mas": pa.array((f_unres_mc * alpha_rel_mc).astype(np.float32)),
        "alpha_phot_psf_mas": pa.array(alpha_psf_mc.astype(np.float32)),
        "dchi2_cal_unres": pa.array(dc_cal_unres.astype(np.float32)),
        "dchi2_cal_psf": pa.array(dc_cal_psf.astype(np.float32)),
        "dchi2_cal_dark": pa.array(dc_cal_dark.astype(np.float32)),
        "dchi2_raw_unres": pa.array(dc_raw_unres.astype(np.float32)),
        "dchi2_p90_unres": pa.array(dc_p90_unres.astype(np.float32)),
        "dchi2_5p_unres": pa.array(dc_5p_unres.astype(np.float32)),
        "dlogL_cal_unres": pa.array((-0.5 * dc_cal_unres).astype(np.float32)),
        "dlogL_cal_psf": pa.array((-0.5 * dc_cal_psf).astype(np.float32)),
    })
    pq.write_table(mc_tbl, RES_DIR / "per_draw_exclusion_100k.parquet", compression="zstd")
    mc_size_mb = (RES_DIR / "per_draw_exclusion_100k.parquet").stat().st_size / (1024 * 1024)
    print(f"Completed 100,000 MC draws in {time.time() - t1:.1f}s -> results/per_draw_exclusion_100k.parquet ({mc_size_mb:.2f} MiB)")

    # =========================================================================
    # PART 3: PRIMARY MASS BRACKETS (M1=0.29, 0.36) & PHOTOMETRY-CONSERVING SENSITIVITY
    # =========================================================================
    sens_summary = {"target_M_G": mg_obs, "target_parallax_mas": plx_mas, "M1_nominal": M1_NOM}

    # Evaluate M1 sensitivity on a compact 25k subsample for fast exact comparison
    rng_s = np.random.default_rng(999211)
    N_S = 25_000
    a_s = 10.0 ** rng_s.uniform(math.log10(A_MIN), math.log10(A_MAX), N_S)
    e_s = rng_s.uniform(0.0, 0.80, N_S)
    ci_s = rng_s.uniform(-1.0, 1.0, N_S)
    om_s = rng_s.uniform(0.0, 2.0 * math.pi, N_S)
    Om_s = rng_s.uniform(0.0, 2.0 * math.pi, N_S)
    M0_s = rng_s.uniform(0.0, 2.0 * math.pi, N_S)

    m1_brackets = {}
    for label, m1_val in [("M1_029", 0.290), ("M1_0323", 0.323), ("M1_036", 0.360)]:
        m2_s = rng_s.uniform(M2_MIN, min(M2_MAX, m1_val), N_S)
        P_s = np.sqrt((a_s ** 3) / (m1_val + m2_s)) * DAYS_PER_YR
        fp_s, _ = photocenter_factor_unresolved(m1_val, m2_s, interp_mg, 0.0)
        ap_s = fp_s * a_s * plx_mas
        dc_s = np.zeros(N_S)
        for st in range(0, N_S, 5000):
            en = min(N_S, st + 5000)
            sl = slice(st, en)
            Qc, Lc, _ = eng_cal.unit_orbit_projections(P_s[sl], e_s[sl], ci_s[sl], om_s[sl], Om_s[sl], M0_s[sl])
            dc_s[sl] = (ap_s[sl] ** 2) * Qc - 2.0 * ap_s[sl] * Lc
        m1_brackets[label] = {
            "m1_msun": m1_val,
            "m2_range": [M2_MIN, min(M2_MAX, m1_val)],
            "overall_3sig_excl_0p015_300au": float(np.mean(dc_s > 9.0)),
            "excl_0p05_10au": float(np.mean(dc_s[(a_s >= 0.05) & (a_s <= 10.0)] > 9.0)),
            "excl_0p10_10au": float(np.mean(dc_s[(a_s >= 0.10) & (a_s <= 10.0)] > 9.0)),
            "excl_0p10_20au": float(np.mean(dc_s[(a_s >= 0.10) & (a_s <= 20.0)] > 9.0)),
        }
    # Photometry-conserving blended binary check: M_G,tot = M_G,obs = 10.160
    q_pc = rng_s.uniform(0.31, 1.0, N_S)
    q_grid_pc = np.linspace(0.31, 1.0, 50)
    m1_grid_pc = solve_photometry_conserving_masses(q_grid_pc, mg_obs, interp_mg)
    m1_pc = np.interp(q_pc, q_grid_pc, m1_grid_pc)
    m2_pc = q_pc * m1_pc
    P_pc = np.sqrt((a_s ** 3) / (m1_pc + m2_pc)) * DAYS_PER_YR
    fp_pc, _ = photocenter_factor_unresolved(m1_pc, m2_pc, interp_mg, 0.0)
    ap_pc = fp_pc * a_s * plx_mas
    dc_pc = np.zeros(N_S)
    for st in range(0, N_S, 5000):
        en = min(N_S, st + 5000)
        sl = slice(st, en)
        Qc, Lc, _ = eng_cal.unit_orbit_projections(P_pc[sl], e_s[sl], ci_s[sl], om_s[sl], Om_s[sl], M0_s[sl])
        dc_pc[sl] = (ap_pc[sl] ** 2) * Qc - 2.0 * ap_pc[sl] * Lc
    m1_brackets["photometry_conserving_blend"] = {
        "m1_range_msun": [float(m1_pc.min()), float(m1_pc.max())],
        "m2_range_msun": [float(m2_pc.min()), float(m2_pc.max())],
        "overall_3sig_excl_0p015_300au": float(np.mean(dc_pc > 9.0)),
        "excl_0p05_10au": float(np.mean(dc_pc[(a_s >= 0.05) & (a_s <= 10.0)] > 9.0)),
        "excl_0p10_10au": float(np.mean(dc_pc[(a_s >= 0.10) & (a_s <= 10.0)] > 9.0)),
        "excl_0p10_20au": float(np.mean(dc_pc[(a_s >= 0.10) & (a_s <= 20.0)] > 9.0)),
    }
    sens_summary["primary_mass_brackets"] = m1_brackets

    # Compute rich summary statistics across separation & mass regimes from the 100k MC draws
    # Under BOTH uniform e in [0, 0.9] and Kipping/field Beta(0.867, 3.03) weights!
    from scipy.stats import beta as beta_dist
    w_kipping = beta_dist.pdf(np.clip(e_mc, 1e-4, 0.8999), 0.867, 3.03)
    w_thermal = 2.0 * e_mc

    def summarize_regime(mask, weights=None):
        if weights is None:
            w = np.ones(np.sum(mask), dtype=np.float64)
        else:
            w = weights[mask]
        w = w / np.sum(w)
        return {
            "n_draws": int(np.sum(mask)),
            "excl_2sig_cal_unres": float(np.sum(w * (dc_cal_unres[mask] > 4.0))),
            "excl_3sig_cal_unres": float(np.sum(w * (dc_cal_unres[mask] > 9.0))),
            "excl_4sig_cal_unres": float(np.sum(w * (dc_cal_unres[mask] > 16.0))),
            "excl_3sig_cal_psf": float(np.sum(w * (dc_cal_psf[mask] > 9.0))),
            "excl_3sig_cal_dark": float(np.sum(w * (dc_cal_dark[mask] > 9.0))),
            "excl_3sig_raw_unres": float(np.sum(w * (dc_raw_unres[mask] > 9.0))),
            "excl_3sig_p90_unres": float(np.sum(w * (dc_p90_unres[mask] > 9.0))),
            "excl_3sig_5p_unres": float(np.sum(w * (dc_5p_unres[mask] > 9.0))),
            "mean_bf_cal_unres": float(np.sum(w * np.exp(-0.5 * np.clip(dc_cal_unres[mask], -50, 700)))),
            "mean_bf_cal_psf": float(np.sum(w * np.exp(-0.5 * np.clip(dc_cal_psf[mask], -50, 700)))),
        }

    regimes = {}
    bins_a = [
        ("full_0p015_300au", 0.015, 300.0),
        ("0p015_0p05au", 0.015, 0.05),
        ("0p05_0p15au", 0.05, 0.15),
        ("0p15_0p5au", 0.15, 0.5),
        ("0p5_2au", 0.5, 2.0),
        ("2_5au", 2.0, 5.0),
        ("5_15au", 5.0, 15.0),
        ("15_50au", 15.0, 50.0),
        ("50_300au", 50.0, 300.0),
        ("sweetspot_0p15_10au", 0.15, 10.0),
        ("sweetspot_0p10_15au", 0.10, 15.0),
    ]
    for bname, alo, ahi in bins_a:
        m_all = (a_mc >= alo) & (a_mc <= ahi)
        m_unequal = m_all & (q_mc <= 0.85)   # M2 <= 0.275 Msun (away from equal-mass photocenter blindness)
        m_twin = m_all & (q_mc > 0.90)       # M2 in (0.291, 0.323] Msun (photocenter blindness ridge)
        regimes[bname] = {
            "all_q_unif_e": summarize_regime(m_all, None),
            "all_q_kipping_e": summarize_regime(m_all, w_kipping),
            "all_q_thermal_e": summarize_regime(m_all, w_thermal),
            "q_le_0p85_unif_e": summarize_regime(m_unequal, None),
            "q_gt_0p90_unif_e": summarize_regime(m_twin, None),
        }
    sens_summary["regimes"] = regimes

    # Print crisp quantitative table
    print("\n" + "=" * 96)
    print("EXCLUSION PROFILE SUMMARY (3-sigma: Delta_chi2 > 9.0 | M1=0.323 Msun, M2 in [0.10, 0.323] Msun)")
    print("=" * 96)
    print(f"{'Semi-major axis bin':22s} | {'All q (Unres)':13s} | {'All q (PSF)':11s} | {'All q (p90)':11s} | {'q<=0.85':9s} | {'q>0.90':9s} | {'Kipping e':9s} | {'Mean BF':8s}")
    print("-" * 96)
    for bname, _, _ in bins_a:
        r = regimes[bname]
        u = r["all_q_unif_e"]
        k = r["all_q_kipping_e"]
        un = r["q_le_0p85_unif_e"]
        tw = r["q_gt_0p90_unif_e"]
        print(
            f"{bname:22s} | {100*u['excl_3sig_cal_unres']:11.2f}% | "
            f"{100*u['excl_3sig_cal_psf']:9.2f}% | "
            f"{100*u['excl_3sig_p90_unres']:9.2f}% | "
            f"{100*un['excl_3sig_cal_unres']:7.2f}% | "
            f"{100*tw['excl_3sig_cal_unres']:7.2f}% | "
            f"{100*k['excl_3sig_cal_unres']:7.2f}% | "
            f"{u['mean_bf_cal_unres']:8.4f}"
        )

    print("\nPrimary mass & blended-photometry sensitivity (3-sigma unresolved, calibrated):")
    for k, v in m1_brackets.items():
        print(f"  {k:28s}: full={100*v['overall_3sig_excl_0p015_300au']:.2f}%, 0.05-10au={100*v['excl_0p05_10au']:.2f}%, 0.1-10au={100*v['excl_0p10_10au']:.2f}%, 0.1-20au={100*v['excl_0p10_20au']:.2f}%")

    # Also compute mass-dependent 90% and 50% exclusion boundaries in a (au) at e=0.2 (typical)
    sub_e = grid_df[np.isclose(grid_df["e"], 0.2)]
    bounds = {}
    for m2_t in [0.10, 0.16, 0.22, 0.28, 0.30, 0.315, 0.321, 0.323]:
        s_m = sub_e[np.isclose(sub_e["m2_msun"], m2_t)].sort_values("a_au")
        a_v = s_m["a_au"].to_numpy()
        ex_v = s_m["frac_excl_3sig_cal"].to_numpy()
        ex_p = s_m["frac_excl_3sig_psf"].to_numpy()
        idx90 = np.where(ex_v >= 0.90)[0]
        idx50 = np.where(ex_v >= 0.50)[0]
        idx90_p = np.where(ex_p >= 0.90)[0]
        bounds[f"M2_{m2_t:.3f}"] = {
            "m2_msun": m2_t,
            "q": round(m2_t / M1_NOM, 4),
            "f_phot_unres": float(s_m["f_phot_unres"].iloc[0]),
            "max_excl_3sig_unres": float(np.max(ex_v)),
            "a_range_90pct_unres_au": [float(a_v[idx90[0]]), float(a_v[idx90[-1]])] if len(idx90) else None,
            "a_range_50pct_unres_au": [float(a_v[idx50[0]]), float(a_v[idx50[-1]])] if len(idx50) else None,
            "a_range_90pct_psf_au": [float(a_v[idx90_p[0]]), float(a_v[idx90_p[-1]])] if len(idx90_p) else None,
        }
    sens_summary["exclusion_boundaries_e0p2"] = bounds

    print("\nSeparation intervals with >=90% and >=50% 3-sigma exclusion (at e=0.2, calibrated):")
    for k, b in bounds.items():
        r90 = f"[{b['a_range_90pct_unres_au'][0]:.3f}, {b['a_range_90pct_unres_au'][1]:.2f}] au" if b["a_range_90pct_unres_au"] else "none"
        r50 = f"[{b['a_range_50pct_unres_au'][0]:.3f}, {b['a_range_50pct_unres_au'][1]:.2f}] au" if b["a_range_50pct_unres_au"] else "none"
        r90p = f"[{b['a_range_90pct_psf_au'][0]:.3f}, {b['a_range_90pct_psf_au'][1]:.2f}] au" if b["a_range_90pct_psf_au"] else "none"
        print(f"  M2={b['m2_msun']:.3f} (q={b['q']:.3f}, f_phot={b['f_phot_unres']:.4f}): max={100*b['max_excl_3sig_unres']:5.1f}% | >=90% unres: {r90:20s} | >=50% unres: {r50:20s} | >=90% PSF-trans: {r90p}")

    with open(RES_DIR / "exclusion_sensitivity.json", "w") as f:
        json.dump(sens_summary, f, indent=2)
    print("\nSaved results/exclusion_sensitivity.json")


if __name__ == "__main__":
    main()
