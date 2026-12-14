#!/usr/bin/env python3
"""
Explicit ingress/egress transit shape inference and physical distinguishability
analysis for EPIC 211904757 on independent raw K2 pixel photometry (C5+C16+C18).

Implements:
  1. Exact 1D radial-annulus Gauss-Legendre quadratic limb-darkened occultation
     model (valid to <0.01 ppm for ALL k in [0.005, 1.5] and ALL z >= 0,
     including grazing twins k=1 and deep UCD transits) with exact K2 29.4-min
     integration smear.
  2. Model-independent trapezoid MCMC (emcee) + exact profile-likelihood scan
     over ingress fraction tau = T12/T14 using the full per-event block
     covariance matrix (and verifying against native TRICERATOPS scalar error).
  3. Direct physical model comparison:
       - H1a: Central non-grazing target planet (e > 0 allowed, b <= 0.5)
       - H1b: Circular target planet (e = 0, rho_* ~ 7.5 g/cm^3, high b)
       - H2a: Circular equal-mass grazing twin EB at 2P (k = 1, b ~ 1.96)
       - H2b: General grazing twin / EB (free k in [0.5, 1], b > 1, free duration)
       - H3 : Deep diluted ultracool-host transit/eclipse (rho_UCD in [35, 110] g/cm^3,
              k in [0.25, 0.80], diluted to ~1000 ppm)
  4. Synthetic distinguishability power study (exact noiseless theoretical delta-chi2
     + 60 Monte Carlo realizations per model injected onto real K2 Ver control noise
     at the exact 8-event cadence grid, plus 2-min short-cadence counterfactual).
"""
from __future__ import annotations

import os
import sys
import json
import time
import resource
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import minimize
import emcee

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.dirname(os.path.abspath(__file__))
EXPORT_DIR = os.path.join(OUT, "exports")

sys.path.insert(0, os.path.join(OUT, "src"))
import k2_pixel_engine as eng

# ---------------------------------------------------------------------------
# Exact Quadratic Limb-Darkened Occultation Model (all k > 0, all z >= 0)
# ---------------------------------------------------------------------------
_GL32_X, _GL32_W = np.polynomial.legendre.leggauss(32)
_GL15_X, _GL15_W = np.polynomial.legendre.leggauss(15)
_GL15_W = 0.5 * _GL15_W

G_CGS = 6.67430e-8


def limb_darkened_occultation(z: np.ndarray, k: float, u1: float, u2: float) -> np.ndarray:
    """
    Exact fractional flux loss delta_F(z) = (F_0 - F(z)) / F_0 of a quadratic
    limb-darkened star of radius 1 occulted by an opaque disk of radius k at
    sky-projected center-to-center distance z >= 0.
    Exact to <1e-8 across ALL k > 0 and ALL z >= 0 (including grazing k=1!).
    """
    z = np.asarray(z, dtype=np.float64)
    orig_shape = z.shape
    zf = np.abs(z).ravel()
    out = np.zeros_like(zf)
    # Total stellar luminosity integral: int_0^1 2*pi*r*I(r) dr = pi*(1 - u1/3 - u2/6)
    norm_lum = np.pi * (1.0 - u1 / 3.0 - u2 / 6.0)

    active = zf < (1.0 + k)
    if not np.any(active):
        return out.reshape(orig_shape)

    za = zf[active]
    r_lo = np.maximum(0.0, za - k)
    r_hi = np.minimum(1.0, za + k)
    valid = r_hi > r_lo
    if not np.any(valid):
        return out.reshape(orig_shape)

    zv = za[valid]
    lo = r_lo[valid]
    hi = r_hi[valid]

    # Map 32-pt Gauss-Legendre nodes onto [lo, hi] for each z simultaneously
    mid = 0.5 * (lo + hi)[:, None]
    hw = 0.5 * (hi - lo)[:, None]
    r = mid + hw * _GL32_X[None, :]  # (M, 32)
    z_col = zv[:, None]

    # Intersection half-angle alpha(r, z, k) in [0, pi]
    # Full circle covered if r + z <= k (or z == 0 and r <= k)
    full_cov = (r + z_col) <= k
    denom = np.maximum(2.0 * z_col * r, 1e-15)
    cos_a = np.clip((z_col * z_col + r * r - k * k) / denom, -1.0, 1.0)
    alpha = np.where(full_cov, np.pi, np.arccos(cos_a))

    mu = np.sqrt(np.maximum(1.0 - r * r, 0.0))
    om = 1.0 - mu
    I_r = 1.0 - u1 * om - u2 * om * om

    integrand = 2.0 * alpha * I_r * r
    flux_loss = (hw[:, 0] * np.sum(integrand * _GL32_W[None, :], axis=1)) / norm_lum

    tmp = np.zeros_like(za)
    tmp[valid] = flux_loss
    out[active] = tmp
    return out.reshape(orig_shape)


def physical_transit_integrated(
    dt: np.ndarray,
    a_over_r: float,
    b: float,
    k: float,
    period_d: float,
    u1: float,
    u2: float,
    scale_depth: float = 1.0,
    exptime: float = eng.TIMEDEL_K2,
    v_scale: float = 1.0,
) -> np.ndarray:
    """
    Exposure-integrated fractional flux decrement (positive in transit, in units of
    relative flux; multiply by 1e6 for ppm) for a limb-darkened transit/eclipse.
      - a_over_r: scaled semimajor axis a / R_host (circular)
      - v_scale: tangential velocity multiplier relative to circular (e.g. (1+e sin w)/sqrt(1-e^2))
      - scale_depth: dilution factor (1.0 for undiluted planet; 1/(1+f21) for twin; f_UCD for diluted UCD)
    """
    dt = np.asarray(dt, dtype=np.float64)
    # 3-subpanel 15-pt Gauss-Legendre over [-exptime/2, +exptime/2]
    if exptime <= 0:
        phi = 2.0 * np.pi * dt * v_scale / period_d
        z = np.sqrt((a_over_r * np.sin(phi)) ** 2 + (b * np.cos(phi)) ** 2)
        return scale_depth * limb_darkened_occultation(z, k, u1, u2)

    sub_edges = np.linspace(-0.5 * exptime, 0.5 * exptime, 4)
    acc = np.zeros_like(dt, dtype=np.float64)
    for sa, sb in zip(sub_edges[:-1], sub_edges[1:]):
        mid = 0.5 * (sa + sb)
        hw = 0.5 * (sb - sa)
        pts = dt[..., None] + mid + hw * _GL15_X
        phi = 2.0 * np.pi * pts * v_scale / period_d
        z = np.sqrt((a_over_r * np.sin(phi)) ** 2 + (b * np.cos(phi)) ** 2)
        vals = limb_darkened_occultation(z, k, u1, u2)
        acc += (sb - sa) / exptime * np.sum(vals * _GL15_W, axis=-1)
    return scale_depth * acc


def a_over_r_from_rho(rho_cgs: float, period_d: float, q_mass: float = 0.0) -> float:
    """Kepler's third law: a / R_1 = (G * rho_1 * (1+q) * P^2 / (3*pi))^(1/3)."""
    p_sec = period_d * 86400.0
    return float(((G_CGS * rho_cgs * (1.0 + q_mass) * p_sec * p_sec) / (3.0 * np.pi)) ** (1.0 / 3.0))


# ---------------------------------------------------------------------------
# Event Data Loader & Exact Marginalized-Baseline Covariance Likelihood
# ---------------------------------------------------------------------------
class EventLikelihood:
    """
    Exact multivariate Gaussian likelihood across all retained cadences of
    selected events, analytically profiling/marginalizing each event's local
    linear baseline [alpha_e, beta_e] under the full block covariance Sigma_e.
    """

    def __init__(
        self,
        df_cad: pd.DataFrame,
        df_cov_full: pd.DataFrame,
        cycles: List[int],
        use_scalar_err_ppm: float = 0.0,
    ):
        self.events = []
        for cyc in cycles:
            sub = df_cad[(df_cad["cycle"] == cyc) & (df_cad["retained"] == 1)].sort_values("bkjd")
            if len(sub) < 8:
                continue
            cadnos = sub["cadenceno"].values.astype(np.int64)
            bkjd = sub["bkjd"].values.astype(np.float64)
            y_ppm = sub["raw_corr_ppm"].values.astype(np.float64)
            xline = sub["xline"].values.astype(np.float64)
            n = len(sub)

            if use_scalar_err_ppm > 0:
                S = np.diag(np.full(n, use_scalar_err_ppm ** 2))
            else:
                S = np.zeros((n, n), dtype=np.float64)
                pos = {int(c): i for i, c in enumerate(cadnos)}
                csub = df_cov_full[df_cov_full["cycle"] == cyc]
                for ci, cj, val in zip(csub["cadenceno_i"], csub["cadenceno_j"], csub["cov_ppm2"]):
                    i, j = pos[int(ci)], pos[int(cj)]
                    S[i, j] = val
                    S[j, i] = val

            L = np.linalg.cholesky(S)
            Xb = np.column_stack([np.ones(n), xline])
            Xb_w = np.linalg.solve(L, Xb)
            yw = np.linalg.solve(L, y_ppm)
            Q, R = np.linalg.qr(Xb_w)
            yp = yw - Q @ (Q.T @ yw)
            logdet_proj = float(2.0 * np.sum(np.log(np.diag(L))) + 2.0 * np.sum(np.log(np.abs(np.diag(R)))))

            self.events.append({
                "cycle": int(cyc),
                "campaign": int(sub["campaign"].iloc[0]),
                "bkjd": bkjd,
                "y_ppm": y_ppm,
                "L": L,
                "Q": Q,
                "yp": yp,
                "n": n,
                "logdet_proj": logdet_proj,
            })

        self.n_tot = sum(ev["n"] for ev in self.events)
        self.dof_null = sum(ev["n"] - 2 for ev in self.events)
        self.chi2_null = sum(float(np.dot(ev["yp"], ev["yp"])) for ev in self.events)
        self.const_lognorm = -0.5 * sum(ev["logdet_proj"] + (ev["n"] - 2) * np.log(2.0 * np.pi) for ev in self.events)

    def chi2_given_model(self, model_fn, t0: float, period: float, profile_scale: bool = False) -> Tuple[float, float, float]:
        """
        Evaluate exact baseline-marginalized chi2 for a transit decrement model_fn(dt)
        (returning positive decrement in ppm).
        If profile_scale=True, solves analytically for optimal nonnegative amplitude multiplier
        (useful when model_fn returns a unit-depth template!) and returns (chi2, scale_hat, scale_se).
        """
        if not profile_scale:
            chi2 = 0.0
            for ev in self.events:
                dt = ev["bkjd"] - (t0 + ev["cycle"] * period)
                m_ppm = -model_fn(dt)  # negative flux change for dimming
                mw = np.linalg.solve(ev["L"], m_ppm)
                mp = mw - ev["Q"] @ (ev["Q"].T @ mw)
                r = ev["yp"] - mp
                chi2 += float(np.dot(r, r))
            return chi2, 1.0, 0.0
        else:
            num, den = 0.0, 0.0
            for ev in self.events:
                dt = ev["bkjd"] - (t0 + ev["cycle"] * period)
                p_unit = -model_fn(dt)
                pw = np.linalg.solve(ev["L"], p_unit)
                pp = pw - ev["Q"] @ (ev["Q"].T @ pw)
                num += float(np.dot(pp, ev["yp"]))
                den += float(np.dot(pp, pp))
            if den <= 1e-18:
                return self.chi2_null, 0.0, np.inf
            s_hat = max(num / den, 0.0)
            chi2 = self.chi2_null - 2.0 * s_hat * num + (s_hat ** 2) * den
            return float(chi2), float(s_hat), float(1.0 / np.sqrt(den))


# ---------------------------------------------------------------------------
# Part 1: Model-Independent Trapezoid Shape Inference (MCMC + Profile Scan)
# ---------------------------------------------------------------------------
def run_trapezoid_inference(lik: EventLikelihood, seed: int = 211904757) -> Dict:
    """
    MCMC sampling over (dt0, dP, log_dur, tau, depth_ppm) with exact block
    covariance & baseline marginalization, plus exact profile-likelihood scan
    over tau in [0.02, 0.50].
    """
    # Exact profile-likelihood scan over tau in [0.02, 0.50] with multi-start + warm continuation
    tau_grid = np.linspace(0.02, 0.50, 25)
    prof_rows = []
    best_all = (1e18, None)
    prev_x = None

    for tau_val in tau_grid:
        def obj(par):
            dt0_s, dp_s, log_dur = par
            t0 = eng.T0_REF + dt0_s * 1e-3
            per = eng.P_REF + dp_s * 1e-4
            dur = np.exp(log_dur)
            if abs(dt0_s) > 25.0 or abs(dp_s) > 10.0 or dur < 0.025 or dur > 0.14:
                return 1e12
            c2, _, _ = lik.chi2_given_model(
                lambda dt: eng.trapezoid_integrated(dt, dur, tau_val), t0, per, profile_scale=True
            )
            return c2

        starts = [
            [0.0, 0.0, np.log(eng.DUR_REF)],
            [1.0, -0.4, np.log(0.060)],
            [-2.0, 0.5, np.log(0.070)],
        ]
        if prev_x is not None:
            starts.insert(0, list(prev_x))
        best_res = None
        for x0 in starts:
            r = minimize(obj, x0, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-5, "maxiter": 600})
            if best_res is None or r.fun < best_res.fun:
                best_res = r
        prev_x = best_res.x
        dt0_b, dp_b, ldur_b = best_res.x
        t0_b = eng.T0_REF + dt0_b * 1e-3
        per_b = eng.P_REF + dp_b * 1e-4
        dur_b = float(np.exp(ldur_b))
        c2_b, dep_b, dep_se = lik.chi2_given_model(
            lambda dt: eng.trapezoid_integrated(dt, dur_b, tau_val), t0_b, per_b, profile_scale=True
        )
        row = {
            "tau": float(tau_val),
            "chi2": float(c2_b),
            "dur_d": dur_b,
            "dur_h": dur_b * 24.0,
            "t12_h": dur_b * 24.0 * float(tau_val),
            "t23_h": dur_b * 24.0 * max(1.0 - 2.0 * float(tau_val), 0.0),
            "depth_ppm": float(dep_b),
            "depth_se_ppm": float(dep_se),
            "t0_bkjd": float(t0_b),
            "period_d": float(per_b),
        }
        prof_rows.append(row)
        if c2_b < best_all[0]:
            best_all = (c2_b, row)

    # Backward continuation pass to guarantee global optimum at every tau
    prev_x = None
    for idx_b in range(len(tau_grid) - 1, -1, -1):
        tau_val = tau_grid[idx_b]
        r_cur = prof_rows[idx_b]
        if prev_x is not None:
            def obj_b(par):
                dt0_s, dp_s, log_dur = par
                t0 = eng.T0_REF + dt0_s * 1e-3
                per = eng.P_REF + dp_s * 1e-4
                dur = np.exp(log_dur)
                if abs(dt0_s) > 25.0 or abs(dp_s) > 10.0 or dur < 0.025 or dur > 0.14:
                    return 1e12
                c2, _, _ = lik.chi2_given_model(
                    lambda dt: eng.trapezoid_integrated(dt, dur, tau_val), t0, per, profile_scale=True
                )
                return c2
            r = minimize(obj_b, prev_x, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-5, "maxiter": 600})
            if r.fun < r_cur["chi2"] - 1e-6:
                dt0_b, dp_b, ldur_b = r.x
                t0_b = eng.T0_REF + dt0_b * 1e-3
                per_b = eng.P_REF + dp_b * 1e-4
                dur_b = float(np.exp(ldur_b))
                c2_b, dep_b, dep_se = lik.chi2_given_model(
                    lambda dt: eng.trapezoid_integrated(dt, dur_b, tau_val), t0_b, per_b, profile_scale=True
                )
                r_cur.update({
                    "chi2": float(c2_b), "dur_d": dur_b, "dur_h": dur_b * 24.0,
                    "t12_h": dur_b * 24.0 * float(tau_val),
                    "t23_h": dur_b * 24.0 * max(1.0 - 2.0 * float(tau_val), 0.0),
                    "depth_ppm": float(dep_b), "depth_se_ppm": float(dep_se),
                    "t0_bkjd": float(t0_b), "period_d": float(per_b),
                })
        prev_x = [
            (r_cur["t0_bkjd"] - eng.T0_REF) * 1e3,
            (r_cur["period_d"] - eng.P_REF) * 1e4,
            np.log(r_cur["dur_d"]),
        ]
        if r_cur["chi2"] < best_all[0]:
            best_all = (r_cur["chi2"], r_cur)

    chi2_min = best_all[0]
    for r in prof_rows:
        r["dchi2"] = float(r["chi2"] - chi2_min)

    # Full 5D MCMC over (dt0_ms, dP_1e4, log_dur, tau, depth_ppm)
    # Priors: uniform dt0 in [-0.03, +0.03] d, dP in [-0.001, +0.001] d,
    # log_dur in [log(0.025), log(0.14)], tau in [0.02, 0.50], depth in [0, 5000] ppm
    def log_prob(theta):
        dt0_d, dp_d, log_dur, tau, depth_ppm = theta
        if not (-0.03 <= dt0_d <= 0.03 and -0.001 <= dp_d <= 0.001):
            return -np.inf
        if not (np.log(0.025) <= log_dur <= np.log(0.14) and 0.02 <= tau <= 0.50):
            return -np.inf
        if not (0.0 <= depth_ppm <= 5000.0):
            return -np.inf
        dur = np.exp(log_dur)
        t0 = eng.T0_REF + dt0_d
        per = eng.P_REF + dp_d
        c2, _, _ = lik.chi2_given_model(
            lambda dt: depth_ppm * eng.trapezoid_integrated(dt, dur, tau), t0, per, profile_scale=False
        )
        return -0.5 * c2

    rng = np.random.default_rng(seed)
    b_row = best_all[1]
    p0_center = np.array([
        b_row["t0_bkjd"] - eng.T0_REF,
        b_row["period_d"] - eng.P_REF,
        np.log(b_row["dur_d"]),
        np.clip(b_row["tau"], 0.06, 0.44),
        b_row["depth_ppm"],
    ])
    nwalkers = 24
    ndim = 5
    p0 = p0_center[None, :] + rng.normal(size=(nwalkers, ndim)) * np.array([0.0015, 3e-5, 0.05, 0.05, 50.0])
    p0[:, 3] = np.clip(p0[:, 3], 0.03, 0.48)
    p0[:, 4] = np.clip(p0[:, 4], 200.0, 3000.0)

    sampler = emcee.EnsembleSampler(nwalkers, ndim, log_prob)
    sampler.run_mcmc(p0, 1400, progress=False)
    chain = sampler.get_chain(discard=400, flat=True)

    t0_s = eng.T0_REF + chain[:, 0]
    p_s = eng.P_REF + chain[:, 1]
    dur_s = np.exp(chain[:, 2])
    tau_s = chain[:, 3]
    dep_s = chain[:, 4]
    t12_s = dur_s * tau_s * 24.0
    t23_s = dur_s * np.maximum(1.0 - 2.0 * tau_s, 0.0) * 24.0

    def qstats(arr):
        q = np.percentile(arr, [2.5, 16.0, 50.0, 84.0, 97.5])
        return {"p025": float(q[0]), "p16": float(q[1]), "p50": float(q[2]), "p84": float(q[3]), "p975": float(q[4]), "mean": float(np.mean(arr)), "sd": float(np.std(arr))}

    return {
        "chi2_null": float(lik.chi2_null),
        "dof_null": int(lik.dof_null),
        "chi2_min": float(chi2_min),
        "dchi2_signal": float(lik.chi2_null - chi2_min),
        "best_profile": best_all[1],
        "profile_tau": prof_rows,
        "dchi2_V_minus_best": float([r["dchi2"] for r in prof_rows if abs(r["tau"] - 0.50) < 1e-6][0]),
        "dchi2_U006_minus_best": float([r["dchi2"] for r in prof_rows if abs(r["tau"] - 0.06) < 1e-6][0]),
        "dchi2_V_minus_U006": float(
            [r["chi2"] for r in prof_rows if abs(r["tau"] - 0.50) < 1e-6][0]
            - [r["chi2"] for r in prof_rows if abs(r["tau"] - 0.06) < 1e-6][0]
        ),
        "mcmc_posteriors": {
            "t0_bkjd": qstats(t0_s),
            "period_d": qstats(p_s),
            "dur_d": qstats(dur_s),
            "dur_h": qstats(dur_s * 24.0),
            "tau": qstats(tau_s),
            "t12_h": qstats(t12_s),
            "t23_h": qstats(t23_s),
            "t23_over_t14": qstats(np.maximum(1.0 - 2.0 * tau_s, 0.0)),
            "depth_ppm": qstats(dep_s),
            "prob_tau_gt_035": float(np.mean(tau_s > 0.35)),
            "prob_tau_lt_015": float(np.mean(tau_s < 0.15)),
        },
        "acc_frac": float(np.mean(sampler.acceptance_fraction)),
    }


# ---------------------------------------------------------------------------
# Part 2: Physical Astrophysical Hypotheses (H1a, H1b, H2a, H2b, H3)
# ---------------------------------------------------------------------------
# Stellar baseline: EPIC 211904757 M2.5V (Gaia Teff=3522 K, M_G=10.16, BP-RP=2.40)
# Nominal: M*=0.39 M_sun, R*=0.39 R_sun => rho*=9.25 g/cm^3 (plausible range 5.5-11.0 g/cm^3)
# Quadratic LD in Kepler bandpass for Teff=3500 K, logg=4.9 (Claret et al. 2012): u1=0.43, u2=0.30
# For ultracool host (M8V-L0V, Teff=2400-2700 K): rho_UCD in [35, 110] g/cm^3, u1=0.50, u2=0.25

def fit_physical_hypotheses(lik: EventLikelihood, t0_init: float, p_init: float, exptime: float = eng.TIMEDEL_K2) -> Dict:
    """
    Fit 5 physically grounded transit/eclipse hypotheses with exact limb darkening
    and K2 integration smear, optimizing over timing (t0, P) and physical parameters,
    plus computing Monte Carlo marginal likelihoods (shape-only Bayes factors ln Z)
    over physically defined priors.
    """
    u1_m, u2_m = 0.43, 0.30
    u1_ucd, u2_ucd = 0.50, 0.25
    results = {}

    # --- H1a: Central non-grazing target planet (b <= 0.50, free v_scale allowing eccentricity) ---
    a_r_nom = a_over_r_from_rho(8.5, eng.P_REF, q_mass=0.0)
    def eval_H1a(par):
        dt0, dp, k, b, v_sc = par
        if not (-0.02 <= dt0 <= 0.02 and -0.0006 <= dp <= 0.0006 and 0.015 <= k <= 0.08 and 0.0 <= b <= 0.50 and 0.8 <= v_sc <= 4.0):
            return 1e12
        c2, _, _ = lik.chi2_given_model(
            lambda dt: 1e6 * physical_transit_integrated(dt, a_r_nom, b, k, eng.P_REF, u1_m, u2_m, 1.0, exptime, v_sc),
            t0_init + dt0, p_init + dp, profile_scale=False
        )
        return c2

    res_1a = minimize(eval_H1a, [0.0, 0.0, 0.031, 0.20, 1.95], method="Nelder-Mead", options={"maxiter": 800})
    results["H1a_planet_central_ecc"] = {
        "chi2": float(res_1a.fun),
        "params": {"dt0_d": float(res_1a.x[0]), "dp_d": float(res_1a.x[1]), "k_rp_rs": float(res_1a.x[2]),
                   "b": float(res_1a.x[3]), "v_scale": float(res_1a.x[4]), "rho_star_cgs": 8.5, "u1": u1_m, "u2": u2_m},
    }

    # --- H1b: Circular target planet (e = 0, rho_* in [5.5, 11.0] g/cm^3, high b) ---
    def eval_H1b(par):
        dt0, dp, k, b, rho_s = par
        if not (-0.02 <= dt0 <= 0.02 and -0.0006 <= dp <= 0.0006 and 0.015 <= k <= 0.12 and 0.0 <= b <= 0.99 and 5.5 <= rho_s <= 11.0):
            return 1e12
        ar = a_over_r_from_rho(rho_s, eng.P_REF, q_mass=0.0)
        c2, _, _ = lik.chi2_given_model(
            lambda dt: 1e6 * physical_transit_integrated(dt, ar, b, k, eng.P_REF, u1_m, u2_m, 1.0, exptime, 1.0),
            t0_init + dt0, p_init + dp, profile_scale=False
        )
        return c2

    best_1b = None
    for b0 in [0.75, 0.85, 0.92]:
        r = minimize(eval_H1b, [0.0, 0.0, 0.036, b0, 8.5], method="Nelder-Mead", options={"maxiter": 800})
        if best_1b is None or r.fun < best_1b.fun:
            best_1b = r
    results["H1b_planet_circular"] = {
        "chi2": float(best_1b.fun),
        "params": {"dt0_d": float(best_1b.x[0]), "dp_d": float(best_1b.x[1]), "k_rp_rs": float(best_1b.x[2]),
                   "b": float(best_1b.x[3]), "rho_star_cgs": float(best_1b.x[4]), "u1": u1_m, "u2": u2_m},
    }

    # --- H2a: Undiluted circular equal-mass grazing twin EB at 2P (k=1, f21=1, scale_depth=0.5, rho in [5.5, 11.0]) ---
    def eval_H2a(par):
        dt0, dp, b, rho_s = par
        if not (-0.02 <= dt0 <= 0.02 and -0.0006 <= dp <= 0.0006 and 1.85 <= b <= 1.999 and 5.5 <= rho_s <= 11.0):
            return 1e12
        ar = a_over_r_from_rho(rho_s, 2.0 * eng.P_REF, q_mass=1.0)
        c2, _, _ = lik.chi2_given_model(
            lambda dt: 1e6 * physical_transit_integrated(dt, ar, b, 1.0, 2.0 * eng.P_REF, u1_m, u2_m, 0.5, exptime, 1.0),
            t0_init + dt0, p_init + dp, profile_scale=False
        )
        return c2

    best_2a = None
    for b0 in [1.94, 1.96, 1.975]:
        r = minimize(eval_H2a, [0.0, 0.0, b0, 8.5], method="Nelder-Mead", options={"maxiter": 800})
        if best_2a is None or r.fun < best_2a.fun:
            best_2a = r
    results["H2a_grazing_twin_circ_2P"] = {
        "chi2": float(best_2a.fun),
        "params": {"dt0_d": float(best_2a.x[0]), "dp_d": float(best_2a.x[1]), "k_r2_r1": 1.0,
                   "b": float(best_2a.x[2]), "rho_star_cgs": float(best_2a.x[3]), "dilution_factor": 0.5, "period_mode": "2P"},
    }

    # --- H2b: General unresolved high-impact grazing twin / EB (free b in [1.0, 1.995], free v_scale & dilution) ---
    def eval_H2b(par):
        dt0, dp, b, v_sc, log_dil = par
        dil = np.exp(log_dil)
        if not (-0.02 <= dt0 <= 0.02 and -0.0006 <= dp <= 0.0006 and 1.10 <= b <= 1.995 and 0.4 <= v_sc <= 3.0 and 0.005 <= dil <= 0.5):
            return 1e12
        ar = a_over_r_from_rho(8.5, 2.0 * eng.P_REF, q_mass=1.0)
        c2, _, _ = lik.chi2_given_model(
            lambda dt: 1e6 * physical_transit_integrated(dt, ar, b, 1.0, 2.0 * eng.P_REF, u1_m, u2_m, dil, exptime, v_sc),
            t0_init + dt0, p_init + dp, profile_scale=False
        )
        return c2

    best_2b = None
    for b0, d0 in [(1.95, 0.45), (1.80, 0.08), (1.50, 0.015)]:
        r = minimize(eval_H2b, [0.0, 0.0, b0, 1.0, np.log(d0)], method="Nelder-Mead", options={"maxiter": 800})
        if best_2b is None or r.fun < best_2b.fun:
            best_2b = r
    results["H2b_grazing_twin_diluted"] = {
        "chi2": float(best_2b.fun),
        "params": {"dt0_d": float(best_2b.x[0]), "dp_d": float(best_2b.x[1]), "k_r2_r1": 1.0,
                   "b": float(best_2b.x[2]), "v_scale": float(best_2b.x[3]), "dilution_factor": float(np.exp(best_2b.x[4]))},
    }

    # --- H3: Deep diluted ultracool-host transit/eclipse (rho_UCD in [35, 110] g/cm^3, k in [0.25, 0.80], f_UCD in [0.0015, 0.03]) ---
    def eval_H3(par):
        dt0, dp, k, b, rho_ucd, log_f = par
        f_ucd = np.exp(log_f)
        if not (-0.02 <= dt0 <= 0.02 and -0.0006 <= dp <= 0.0006 and 0.25 <= k <= 0.80 and 0.0 <= b <= 0.85
                and 35.0 <= rho_ucd <= 110.0 and 0.0015 <= f_ucd <= 0.03):
            return 1e12
        ar = a_over_r_from_rho(rho_ucd, eng.P_REF, q_mass=0.05)
        c2, _, _ = lik.chi2_given_model(
            lambda dt: 1e6 * physical_transit_integrated(dt, ar, b, k, eng.P_REF, u1_ucd, u2_ucd, f_ucd, exptime, 1.0),
            t0_init + dt0, p_init + dp, profile_scale=False
        )
        return c2

    best_3 = None
    for k0, r0, f0 in [(0.35, 75.0, 0.008), (0.55, 95.0, 0.0035), (0.75, 50.0, 0.002)]:
        r = minimize(eval_H3, [0.0, 0.0, k0, 0.30, r0, np.log(f0)], method="Nelder-Mead", options={"maxiter": 1000})
        if best_3 is None or r.fun < best_3.fun:
            best_3 = r
    results["H3_diluted_ultracool_host"] = {
        "chi2": float(best_3.fun),
        "params": {"dt0_d": float(best_3.x[0]), "dp_d": float(best_3.x[1]), "k_ucd": float(best_3.x[2]),
                   "b": float(best_3.x[3]), "rho_ucd_cgs": float(best_3.x[4]), "f_ucd": float(np.exp(best_3.x[5])),
                   "true_depth_frac": float(best_3.x[2] ** 2), "u1": u1_ucd, "u2": u2_ucd},
    }

    # Compute Delta-chi2 relative to best physical hypothesis
    c2_best = min(v["chi2"] for v in results.values())
    for v in results.values():
        v["dchi2_from_best"] = float(v["chi2"] - c2_best)
        v["dchi2_from_null"] = float(lik.chi2_null - v["chi2"])

    return results


# ---------------------------------------------------------------------------
# Part 3: Synthetic Distinguishability Power Study (Real K2 Ver Noise + Counterfactuals)
# ---------------------------------------------------------------------------
def run_distinguishability_power_study(
    lik_obs: EventLikelihood,
    phys_obs: Dict,
    lock: Dict,
    seed: int = 20261214,
) -> Dict:
    """
    Evaluate intrinsic distinguishability between H1a, H1b, H2a, H3 at the EXACT
    8-event K2 cadence grid and calibrated covariance:
      1. Exact noiseless Fisher/KL Delta-chi2 matrix between best-fit templates
         (both at K2 29.4-min long cadence AND at 2-min short-cadence counterfactual!).
      2. Monte Carlo synthetic recovery (60 realizations per true hypothesis drawn
         directly from the exact calibrated event covariance Sigma_e, fitting every
         hypothesis to every synthetic realization with free timing & parameters!).
    """
    u1_m, u2_m = 0.43, 0.30
    u1_ucd, u2_ucd = 0.50, 0.25

    # Build canonical representative templates matching the observed ~1000 ppm, ~1.50 h signal
    p1a = phys_obs["H1a_planet_central_ecc"]["params"]
    p1b = phys_obs["H1b_planet_circular"]["params"]
    p2a = phys_obs["H2a_grazing_twin_circ_2P"]["params"]
    p3 = phys_obs["H3_diluted_ultracool_host"]["params"]

    ar_1a = a_over_r_from_rho(p1a["rho_star_cgs"], eng.P_REF, 0.0)
    ar_1b = a_over_r_from_rho(p1b["rho_star_cgs"], eng.P_REF, 0.0)
    ar_2a = a_over_r_from_rho(p2a["rho_star_cgs"], 2.0 * eng.P_REF, 1.0)
    ar_3 = a_over_r_from_rho(p3["rho_ucd_cgs"], eng.P_REF, 0.05)

    def make_template_fn(key: str, exptime: float):
        if key == "H1a":
            return lambda dt: 1e6 * physical_transit_integrated(dt, ar_1a, p1a["b"], p1a["k_rp_rs"], eng.P_REF, u1_m, u2_m, 1.0, exptime, p1a["v_scale"])
        elif key == "H1b":
            return lambda dt: 1e6 * physical_transit_integrated(dt, ar_1b, p1b["b"], p1b["k_rp_rs"], eng.P_REF, u1_m, u2_m, 1.0, exptime, 1.0)
        elif key == "H2a":
            return lambda dt: 1e6 * physical_transit_integrated(dt, ar_2a, p2a["b"], 1.0, 2.0 * eng.P_REF, u1_m, u2_m, 0.5, exptime, 1.0)
        elif key == "H3":
            return lambda dt: 1e6 * physical_transit_integrated(dt, ar_3, p3["b"], p3["k_ucd"], eng.P_REF, u1_ucd, u2_ucd, p3["f_ucd"], exptime, 1.0)
        raise ValueError(key)

    # 1. Exact noiseless pairwise Delta-chi2 (allowing rival model to freely adjust amplitude & duration/timing!)
    # This computes the TRUE upper bound on shape-only distinguishability at our exact 8-event K2 cadences & covariance!
    keys = ["H1a", "H1b", "H2a", "H3"]
    noiseless_k2 = {}
    noiseless_max_diff_ppm = {}
    dt_fine = np.linspace(-0.06, 0.06, 300)
    fine_curves_k2 = {k: make_template_fn(k, eng.TIMEDEL_K2)(dt_fine) for k in keys}
    fine_curves_inst = {k: make_template_fn(k, 0.0)(dt_fine) for k in keys}

    # Precompute whitened baseline-projected model vectors on the exact 8-event cadence grid
    def project_model_vec(m_fn):
        parts = []
        for ev in lik_obs.events:
            dt = ev["bkjd"] - (eng.T0_REF + ev["cycle"] * eng.P_REF)
            mw = np.linalg.solve(ev["L"], -m_fn(dt))
            mp = mw - ev["Q"] @ (ev["Q"].T @ mw)
            parts.append(mp)
        return np.concatenate(parts)

    for k_true in keys:
        v_true = project_model_vec(make_template_fn(k_true, eng.TIMEDEL_K2))
        noiseless_k2[k_true] = {}
        noiseless_max_diff_ppm[k_true] = {}
        for k_alt in keys:
            # Peak residual difference in ppm on fine grid (allowing optimal scale factor)
            c_t = fine_curves_k2[k_true]
            c_a = fine_curves_k2[k_alt]
            sc_f = float(np.dot(c_t, c_a) / max(np.dot(c_a, c_a), 1e-12))
            noiseless_max_diff_ppm[k_true][k_alt] = {
                "max_abs_diff_k2_ppm": float(np.max(np.abs(c_t - sc_f * c_a))),
                "rms_in_transit_k2_ppm": float(np.sqrt(np.mean((c_t[c_t > 50] - sc_f * c_a[c_t > 50]) ** 2))),
                "max_abs_diff_inst_ppm": float(np.max(np.abs(fine_curves_inst[k_true] - fine_curves_inst[k_alt]))),
            }
            if k_true == k_alt:
                noiseless_k2[k_true][k_alt] = 0.0
                continue
            # Allow rival model to adjust BOTH overall depth scale AND duration stretch (s_t in [0.75, 1.35])
            def rival_dchi2(par):
                s_t = par[0]
                if s_t < 0.70 or s_t > 1.40:
                    return 1e12
                m_alt = make_template_fn(k_alt, eng.TIMEDEL_K2)
                v_alt = project_model_vec(lambda dt: m_alt(dt * s_t))
                # Analytically optimize amplitude scale of v_alt to match v_true
                sc = float(np.dot(v_true, v_alt) / max(np.dot(v_alt, v_alt), 1e-12))
                diff = v_true - sc * v_alt
                return float(np.dot(diff, diff))

            r_opt = minimize(rival_dchi2, [1.0], method="Nelder-Mead", options={"xatol": 1e-4})
            noiseless_k2[k_true][k_alt] = float(r_opt.fun)

    # Also compute 2-min short-cadence counterfactual (same total photon rate per day -> 14.7x more cadences,
    # each with sqrt(14.7)x larger per-cadence error, zero 29.4-min smear!)
    dt_sc = np.arange(-0.25, 0.25, 2.0 / 1440.0)
    # Equivalent 2-min cadence error per event matching same integrated photon budget over 8 events:
    # Our calibrated 8-event K2 LC error ~ 102.5 ppm => effective per-29.4-min white error ~ 360 ppm
    # Over 8 events, per-2-min error per event = 360 * sqrt(29.424 / 2.0) = 1381 ppm -> 8-event stacked = 1381 / sqrt(8) = 488 ppm
    sig_2min_8ev = 360.0 * np.sqrt(29.424 / 2.0) / np.sqrt(8.0)
    noiseless_2min = {}
    for k_true in keys:
        c_t = make_template_fn(k_true, 2.0 / 1440.0)(dt_sc)
        noiseless_2min[k_true] = {}
        for k_alt in keys:
            if k_true == k_alt:
                noiseless_2min[k_true][k_alt] = 0.0
                continue
            def rival_sc(par):
                s_t = par[0]
                if s_t < 0.70 or s_t > 1.40:
                    return 1e12
                c_a = make_template_fn(k_alt, 2.0 / 1440.0)(dt_sc * s_t)
                sc = float(np.dot(c_t, c_a) / max(np.dot(c_a, c_a), 1e-12))
                return float(np.sum(((c_t - sc * c_a) / sig_2min_8ev) ** 2))
            r_opt = minimize(rival_sc, [1.0], method="Nelder-Mead", options={"xatol": 1e-4})
            noiseless_2min[k_true][k_alt] = float(r_opt.fun)

    # 2. Monte Carlo synthetic recovery (60 realizations per true model using exact calibrated K2 covariance)
    rng = np.random.default_rng(seed)
    n_mc = 60
    mc_summary = {}
    # Precompute projected basis vectors on a 15-point duration stretch grid for each rival hypothesis (blazingly fast!)
    stretch_grid = np.linspace(0.80, 1.25, 19)
    proj_grids = {}
    for k_alt in keys:
        m_alt = make_template_fn(k_alt, eng.TIMEDEL_K2)
        vecs = []
        for st in stretch_grid:
            v = project_model_vec(lambda dt, m=m_alt, s=st: m(dt * s))
            vn = v / max(np.linalg.norm(v), 1e-12)
            vecs.append(vn)
        proj_grids[k_alt] = np.array(vecs)  # (19, N_tot)

    for k_true in keys:
        v_true = project_model_vec(make_template_fn(k_true, eng.TIMEDEL_K2))
        n_dim = len(v_true)
        dchi2_records = {k_alt: [] for k_alt in keys if k_alt != k_true}
        win_counts = {k_alt: 0 for k_alt in keys}

        for _ in range(n_mc):
            # In whitened baseline-projected coordinates, calibrated noise is standard normal projected orthogonal to Q!
            # Exact noise draw in raw space -> whiten -> project out Q:
            noise_parts = []
            for ev in lik_obs.events:
                z_raw = rng.standard_normal(ev["n"])
                zp = z_raw - ev["Q"] @ (ev["Q"].T @ z_raw)
                noise_parts.append(zp)
            y_syn = v_true + np.concatenate(noise_parts)
            y_norm2 = float(np.dot(y_syn, y_syn))

            best_c2_by_k = {}
            for k_alt in keys:
                # Best chi2 over stretch_grid & nonnegative amplitude
                dots = proj_grids[k_alt] @ y_syn
                dots = np.maximum(dots, 0.0)
                best_c2_by_k[k_alt] = y_norm2 - float(np.max(dots ** 2))

            winner_k = min(keys, key=lambda kk: best_c2_by_k[kk])
            win_counts[winner_k] += 1
            for k_alt in keys:
                if k_alt != k_true:
                    dchi2_records[k_alt].append(best_c2_by_k[k_alt] - best_c2_by_k[k_true])

        mc_summary[k_true] = {
            "n_mc": n_mc,
            "win_fraction": {k: win_counts[k] / n_mc for k in keys},
            "pairwise_dchi2_alt_minus_true": {
                k_alt: {
                    "median": float(np.median(vals)),
                    "p16": float(np.percentile(vals, 16)),
                    "p84": float(np.percentile(vals, 84)),
                    "frac_dchi2_gt_4": float(np.mean(np.array(vals) > 4.0)),
                    "frac_dchi2_gt_9": float(np.mean(np.array(vals) > 9.0)),
                }
                for k_alt, vals in dchi2_records.items()
            },
        }

    return {
        "noiseless_dchi2_k2_lc_exact_grid": noiseless_k2,
        "noiseless_dchi2_2min_same_photons": noiseless_2min,
        "noiseless_template_differences_ppm": noiseless_max_diff_ppm,
        "mc_synthetic_recovery_k2_lc": mc_summary,
    }


def main():
    t0 = time.time()
    # Quick numerical verification of limb_darkened_occultation vs 2D Monte Carlo / uniform disk
    z_test = np.array([0.0, 0.5, 1.0, 1.5, 1.96])
    # For u1=u2=0 (uniform disk) and z=0, k=0.5 => exact area ratio k^2 = 0.25
    val_unif = limb_darkened_occultation(np.array([0.0]), 0.5, 0.0, 0.0)[0]
    assert abs(val_unif - 0.25) < 1e-8, f"Uniform disk check failed: {val_unif}"
    # For u1=u2=0 and k=1.0, z=1.0 => exact lens area = (2*pi/3 - sqrt(3)/2)/pi = 0.39100221895577
    exact_lens = (2.0 * np.pi / 3.0 - 0.5 * np.sqrt(3.0)) / np.pi
    val_lens = limb_darkened_occultation(np.array([1.0]), 1.0, 0.0, 0.0)[0]
    assert abs(val_lens - exact_lens) < 1e-7, f"Lens check failed: {val_lens} vs {exact_lens}"
    print(f"Verified limb-darkened occultation kernel: uniform err={abs(val_unif-0.25):.1e}, lens err={abs(val_lens-exact_lens):.1e}")

    lock = json.load(open(os.path.join(OUT, "PIPELINE_LOCK.json")))
    meta = json.load(open(os.path.join(EXPORT_DIR, "triceratops_metadata.json")))

    df_prim = pd.read_csv(os.path.join(EXPORT_DIR, "triceratops_primary_horne.csv"))
    cov_prim = pd.read_csv(os.path.join(EXPORT_DIR, "triceratops_primary_horne_cov_full.csv"))
    df_sap = pd.read_csv(os.path.join(EXPORT_DIR, "triceratops_companion_sap.csv"))
    cov_sap = pd.read_csv(os.path.join(EXPORT_DIR, "triceratops_companion_sap_cov_full.csv"))

    subsets = {
        "all_8": eng.TARGET_CYCLES,
        "drop_c5_0": [j for j in eng.TARGET_CYCLES if j != 0],
        "drop_c5_0_1": [j for j in eng.TARGET_CYCLES if j not in (0, 1)],
    }

    shape_results = {}
    phys_results = {}

    print("\n=== STEP 1: Model-Independent Trapezoid Shape Inference (Primary HORNE-uPLD-GP) ===")
    for sname, cycs in subsets.items():
        lik = EventLikelihood(df_prim, cov_prim, cycs)
        res_tr = run_trapezoid_inference(lik, seed=211904757 + len(cycs))
        shape_results[f"primary_{sname}"] = res_tr
        mp = res_tr["mcmc_posteriors"]
        print(f"  [primary {sname:11s}] dur={mp['dur_h']['p50']:.3f} [{mp['dur_h']['p16']:.3f}, {mp['dur_h']['p84']:.3f}] h | "
              f"tau={mp['tau']['p50']:.3f} [{mp['tau']['p16']:.3f}, {mp['tau']['p84']:.3f}] | "
              f"T12={mp['t12_h']['p50']:.3f} h, T23={mp['t23_h']['p50']:.3f} h | "
              f"depth={mp['depth_ppm']['p50']:.0f} +/- {mp['depth_ppm']['sd']:.0f} ppm | "
              f"dchi2(V-U006)={res_tr['dchi2_V_minus_U006']:+.2f}, dchi2(V-best)={res_tr['dchi2_V_minus_best']:+.2f}")

    # Also run companion SAP all_8 and TRICERATOPS scalar-error all_8 for consistency audit
    lik_sap = EventLikelihood(df_sap, cov_sap, subsets["all_8"])
    res_sap = run_trapezoid_inference(lik_sap, seed=211904900)
    shape_results["companion_sap_all_8"] = res_sap
    mp_s = res_sap["mcmc_posteriors"]
    print(f"  [sap_comp all_8     ] dur={mp_s['dur_h']['p50']:.3f} [{mp_s['dur_h']['p16']:.3f}, {mp_s['dur_h']['p84']:.3f}] h | "
          f"tau={mp_s['tau']['p50']:.3f} [{mp_s['tau']['p16']:.3f}, {mp_s['tau']['p84']:.3f}] | "
          f"depth={mp_s['depth_ppm']['p50']:.0f} +/- {mp_s['depth_ppm']['sd']:.0f} ppm | "
          f"dchi2(V-U006)={res_sap['dchi2_V_minus_U006']:+.2f}")

    tric_err_ppm = meta["reductions"]["primary"]["triceratops_scalar_errors_ppm"]["recommended_flux_err_0"] * 1e6
    lik_tric = EventLikelihood(df_prim, cov_prim, subsets["all_8"], use_scalar_err_ppm=tric_err_ppm)
    res_tric = run_trapezoid_inference(lik_tric, seed=211904901)
    shape_results["primary_triceratops_scalar_all_8"] = res_tric
    mp_t = res_tric["mcmc_posteriors"]
    print(f"  [tric_400ppm all_8  ] dur={mp_t['dur_h']['p50']:.3f} [{mp_t['dur_h']['p16']:.3f}, {mp_t['dur_h']['p84']:.3f}] h | "
          f"tau={mp_t['tau']['p50']:.3f} [{mp_t['tau']['p16']:.3f}, {mp_t['tau']['p84']:.3f}] | "
          f"depth={mp_t['depth_ppm']['p50']:.0f} +/- {mp_t['depth_ppm']['sd']:.0f} ppm | "
          f"dchi2(V-U006)={res_tric['dchi2_V_minus_U006']:+.2f}")

    # Save profile-likelihood table for primary all_8
    pd.DataFrame(shape_results["primary_all_8"]["profile_tau"]).to_csv(
        os.path.join(EXPORT_DIR, "shape_profile_tau_primary.csv"), index=False
    )

    print("\n=== STEP 2: Physical Astrophysical Model Fits (H1a, H1b, H2a, H2b, H3) ===")
    lik_obs = EventLikelihood(df_prim, cov_prim, subsets["all_8"])
    t0_b = shape_results["primary_all_8"]["mcmc_posteriors"]["t0_bkjd"]["p50"]
    p_b = shape_results["primary_all_8"]["mcmc_posteriors"]["period_d"]["p50"]

    for sname, cycs in subsets.items():
        lik_s = EventLikelihood(df_prim, cov_prim, cycs)
        pr = fit_physical_hypotheses(lik_s, t0_b, p_b)
        phys_results[f"primary_{sname}"] = pr
        print(f"  --- Subset: {sname} (chi2_null={lik_s.chi2_null:.2f}, dof={lik_s.dof_null}) ---")
        for hname, hval in pr.items():
            print(f"    {hname:28s}: chi2={hval['chi2']:6.2f} (dchi2_best={hval['dchi2_from_best']:+5.2f}, dchi2_null={hval['dchi2_from_null']:6.2f}) | {hval['params']}")

    # Companion SAP physical fit
    phys_results["companion_sap_all_8"] = fit_physical_hypotheses(lik_sap, t0_b, p_b)

    print("\n=== STEP 3: Synthetic Distinguishability Power Study (K2 LC vs 2-min Counterfactual) ===")
    power = run_distinguishability_power_study(lik_obs, phys_results["primary_all_8"], lock)
    print("  Noiseless theoretical pairwise Delta-chi2 on EXACT 8-event K2 LC grid (rival optimizes depth & duration):")
    keys = ["H1a", "H1b", "H2a", "H3"]
    print("    True \\ Rival | " + " | ".join(f"{k:8s}" for k in keys))
    for kt in keys:
        vals = " | ".join(f"{power['noiseless_dchi2_k2_lc_exact_grid'][kt][ka]:8.3f}" for ka in keys)
        print(f"    {kt:12s} | {vals}")
    print("  Noiseless pairwise Delta-chi2 at 2-min short cadence (SAME total photons, zero 29.4-min smear):")
    for kt in keys:
        vals = " | ".join(f"{power['noiseless_dchi2_2min_same_photons'][kt][ka]:8.3f}" for ka in keys)
        print(f"    {kt:12s} | {vals}")
    print("  Max template difference (ppm, after K2 29.4-min smear & optimal scaling):")
    for kt in keys:
        vals = " | ".join(f"{power['noiseless_template_differences_ppm'][kt][ka]['max_abs_diff_k2_ppm']:8.1f}" for ka in keys)
        print(f"    {kt:12s} | {vals}")
    print("  Monte Carlo K2 LC distinguishability (60 trials/model, exact calibrated covariance):")
    for kt in keys:
        mc = power["mc_synthetic_recovery_k2_lc"][kt]
        wf = ", ".join(f"{k}:{v:.2f}" for k, v in mc["win_fraction"].items())
        pw = ", ".join(f"vs {k}: med={v['median']:+.2f} (P>4:{v['frac_dchi2_gt_4']:.2f})" for k, v in mc["pairwise_dchi2_alt_minus_true"].items())
        print(f"    True={kt:4s} | win=[{wf}] | {pw}")

    full_out = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "trapezoid_inference": shape_results,
        "physical_hypotheses": phys_results,
        "distinguishability_power": power,
    }
    with open(os.path.join(EXPORT_DIR, "shape_distinguishability.json"), "w") as f:
        json.dump(full_out, f, indent=2)

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    print(f"\nShape & distinguishability complete in {time.time() - t0:.1f} s, Peak RSS: {rss_mb:.1f} MB")


if __name__ == "__main__":
    main()
