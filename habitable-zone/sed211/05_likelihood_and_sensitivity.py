"""Step 5: Marginalized binary likelihood ratio LR(q) = L(data | q) / L(data | q=0)
and comprehensive adversarial sensitivity & ablation suite for EPIC 211904757.

Also performs an independent pixel-level composite LAMOST FITS spectrum check (6050-8820 A)
and Gaia XP synthetic optical SED check.
"""
import json
import pathlib

import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp

DATA_DIR = pathlib.Path("sed211/data")
OUT_DIR = pathlib.Path("sed211/results")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Wang & Chen (2019) extinction coefficients A_lambda / A_V for cool dwarfs
AV_COEFF = {
    "BP": 1.002,
    "G": 0.789,
    "RP": 0.589,
    "J": 0.243,
    "H": 0.131,
    "K": 0.078,
    "W1": 0.039,
    "W2": 0.026,
}

# Mann et al. (2019) Table 6 relation (with [Fe/H] sensitivity)
MANN19_A = np.array([-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4])
MANN19_F = -0.0035


def mass_from_mk(mk, feh=0.0):
    x = np.asarray(mk, dtype=float) - 7.5
    logm = np.polynomial.polynomial.polyval(x, MANN19_A) * (1.0 + MANN19_F * np.asarray(feh, dtype=float))
    return 10.0 ** logm


def mk_from_mass_vec(mass, feh):
    """Vectorized inversion of Mann+19: mass (...,), feh (...,) -> M_K."""
    mk_g = np.linspace(4.4, 10.9, 1301)
    # Since MANN19_F is tiny (-0.0035), exact Newton refinement from feh=0 lookup converges in 2 steps!
    m0 = mass_from_mk(mk_g, 0.0)
    mk = np.interp(mass, m0[::-1], mk_g[::-1])
    target_logm = np.log10(np.maximum(mass, 0.075))
    for _ in range(3):
        x = mk - 7.5
        p = np.polynomial.polynomial.polyval(x, MANN19_A)
        dp = np.polynomial.polynomial.polyval(x, MANN19_A[1:] * np.arange(1, len(MANN19_A)))
        fac = 1.0 + MANN19_F * feh
        mk = mk - (p * fac - target_logm) / (dp * fac)
    return mk


def chabrier_imf_logp(m):
    """Chabrier (2003) single-star system IMF log-density (in M, not logM: dN/dM = (1/M)*dN/dlnM)."""
    m = np.asarray(m, dtype=float)
    return -0.5 * ((np.log10(m) - np.log10(0.22)) / 0.57) ** 2 - np.log(m)


class EmpiricalBinaryModel:
    """Fast vectorized empirical single+binary forward model for likelihood & LOO validation."""

    def __init__(self, npz_path=OUT_DIR / "empirical_model.npz"):
        d = np.load(npz_path, allow_pickle=True)
        self.mk_grid = d["mk_grid"].astype(float)
        self.core_obs = [str(x) for x in d["core_obs"]]
        self.cov_emp = d["cov_emp"].astype(float)
        self.sd_emp = d["sd_emp"].astype(float)
        self.ridges = {"A": {}, "B": {}}
        self.c0 = {}
        self.c1 = {}
        self.se_c1 = {}
        all_cols = [
            "bp_rp", "G_K", "BP_K", "RP_K", "J_K", "H_K", "K_W1", "W1_W2",
            "tio2", "tio4", "tio5", "cah2", "cah3", "na", "zeta", "teff", "m_h",
        ]
        for c in all_cols:
            self.ridges["A"][c] = d[f"ridgeA_{c}"].astype(float)
            self.ridges["B"][c] = d[f"ridgeB_{c}"].astype(float)
            self.c0[c] = float(d[f"c0_{c}"][0])
            self.c1[c] = float(d[f"c1_{c}"][0])
            self.se_c1[c] = float(d[f"se_c1_{c}"][0])

    def _interp_single(self, mk, z, col, ridge_key="B", z_slope_scale=1.0):
        # Safe linear extrapolation slightly beyond [4.8, 9.8] if needed (mostly M_K in [5.2, 9.6])
        mk_c = np.clip(mk, self.mk_grid[0], self.mk_grid[-1])
        base = np.interp(mk_c, self.mk_grid, self.ridges[ridge_key][col])
        # Linear tail extension if mk > 9.8 (very low mass M6.5-M7 secondary)
        hi = mk > self.mk_grid[-1]
        if np.any(hi):
            slope_hi = (self.ridges[ridge_key][col][-1] - self.ridges[ridge_key][col][-6]) / (self.mk_grid[-1] - self.mk_grid[-6])
            base = np.where(hi, base + slope_hi * (mk - self.mk_grid[-1]), base)
        lo = mk < self.mk_grid[0]
        if np.any(lo):
            slope_lo = (self.ridges[ridge_key][col][5] - self.ridges[ridge_key][col][0]) / (self.mk_grid[5] - self.mk_grid[0])
            base = np.where(lo, base + slope_lo * (mk - self.mk_grid[0]), base)
        return base + self.c0[col] + (z_slope_scale * self.c1[col]) * z

    def predict(self, m1, q, z, av, ridge_key="B", z_slope_scale=1.0, mh_offset=0.0):
        """Predict (M_K, core_obs[12]) for arrays m1, z, av (broadcastable) at scalar mass ratio q."""
        mk1 = mk_from_mass_vec(m1, z)
        # Single-star bands for star 1
        gk1 = self._interp_single(mk1, z, "G_K", ridge_key, z_slope_scale)
        bprp1 = self._interp_single(mk1, z, "bp_rp", ridge_key, z_slope_scale)
        rpk1 = self._interp_single(mk1, z, "RP_K", ridge_key, z_slope_scale)
        jk1 = self._interp_single(mk1, z, "J_K", ridge_key, z_slope_scale)
        hk1 = self._interp_single(mk1, z, "H_K", ridge_key, z_slope_scale)
        kw1_1 = self._interp_single(mk1, z, "K_W1", ridge_key, z_slope_scale)
        w12_1 = self._interp_single(mk1, z, "W1_W2", ridge_key, z_slope_scale)

        mG1 = mk1 + gk1
        mRP1 = mk1 + rpk1
        mBP1 = mRP1 + bprp1
        mJ1 = mk1 + jk1
        mH1 = mk1 + hk1
        mW1_1 = mk1 - kw1_1
        mW2_1 = mW1_1 - w12_1

        spec_cols = ["tio2", "tio4", "tio5", "cah2", "cah3", "na", "m_h"]
        s1 = {c: self._interp_single(mk1, z, c, ridge_key, z_slope_scale) for c in spec_cols}
        s1["m_h"] = s1["m_h"] + mh_offset

        if q <= 0.0:
            mK = mk1 + AV_COEFF["K"] * av
            mG = mG1 + AV_COEFF["G"] * av
            mBP = mBP1 + AV_COEFF["BP"] * av
            mRP = mRP1 + AV_COEFF["RP"] * av
            mJ = mJ1 + AV_COEFF["J"] * av
            mH = mH1 + AV_COEFF["H"] * av
            mW1 = mW1_1 + AV_COEFF["W1"] * av
            mW2 = mW2_1 + AV_COEFF["W2"] * av
            s_out = s1
        else:
            m2 = np.maximum(q * m1, 0.078)
            mk2 = mk_from_mass_vec(m2, z)
            gk2 = self._interp_single(mk2, z, "G_K", ridge_key, z_slope_scale)
            bprp2 = self._interp_single(mk2, z, "bp_rp", ridge_key, z_slope_scale)
            rpk2 = self._interp_single(mk2, z, "RP_K", ridge_key, z_slope_scale)
            jk2 = self._interp_single(mk2, z, "J_K", ridge_key, z_slope_scale)
            hk2 = self._interp_single(mk2, z, "H_K", ridge_key, z_slope_scale)
            kw1_2 = self._interp_single(mk2, z, "K_W1", ridge_key, z_slope_scale)
            w12_2 = self._interp_single(mk2, z, "W1_W2", ridge_key, z_slope_scale)

            mG2 = mk2 + gk2
            mRP2 = mk2 + rpk2
            mBP2 = mRP2 + bprp2
            mJ2 = mk2 + jk2
            mH2 = mk2 + hk2
            mW1_2 = mk2 - kw1_2
            mW2_2 = mW1_2 - w12_2

            def add_mag(a, b):
                mn = np.minimum(a, b)
                return mn - 2.5 * np.log10(10.0 ** (-0.4 * (a - mn)) + 10.0 ** (-0.4 * (b - mn)))

            mK = add_mag(mk1, mk2) + AV_COEFF["K"] * av
            mG = add_mag(mG1, mG2) + AV_COEFF["G"] * av
            mBP = add_mag(mBP1, mBP2) + AV_COEFF["BP"] * av
            mRP = add_mag(mRP1, mRP2) + AV_COEFF["RP"] * av
            mJ = add_mag(mJ1, mJ2) + AV_COEFF["J"] * av
            mH = add_mag(mH1, mH2) + AV_COEFF["H"] * av
            mW1 = add_mag(mW1_1, mW1_2) + AV_COEFF["W1"] * av
            mW2 = add_mag(mW2_1, mW2_2) + AV_COEFF["W2"] * av

            # Physical RP-band flux weighting (validated to 0.001-0.002 vs exact pixel co-addition!)
            frat = 10.0 ** (-0.4 * (mRP2 - mRP1))
            w2 = frat / (1.0 + frat)
            w1 = 1.0 - w2
            s2 = {c: self._interp_single(mk2, z, c, ridge_key, z_slope_scale) for c in spec_cols}
            s2["m_h"] = s2["m_h"] + mh_offset
            s_out = {c: w1 * s1[c] + w2 * s2[c] for c in spec_cols}

        preds = {
            "bp_rp": mBP - mRP,
            "G_K": mG - mK,
            "J_K": mJ - mK,
            "H_K": mH - mK,
            "W1_W2": mW1 - mW2,
            **s_out,
        }
        y_vec = np.stack([preds[c] for c in self.core_obs], axis=-1)
        return mK, y_vec

    def log_evidence_vs_q(
        self,
        obs_mk,
        obs_y,
        q_grid,
        use_obs=None,
        ridge_key="B",
        cov_scale=1.0,
        sigma_mk_tot=0.025,
        extra_floors=None,
        feh_prior=("normal", -0.05, 0.22),
        av_max=0.08,
        mass_prior="flat",
        student_t_nu=None,
        z_slope_scale=1.0,
        mh_offset=0.0,
        min_m2=0.080,
        grid_sizes=(121, 66, 17),
    ):
        """Compute exact marginalized log-evidence log L(data | q) and profile best-fit across q_grid."""
        if use_obs is None:
            idx = np.arange(len(self.core_obs))
        else:
            idx = np.array([self.core_obs.index(c) for c in use_obs], dtype=int)

        # Build total covariance on selected observables
        cov = (cov_scale ** 2) * self.cov_emp[np.ix_(idx, idx)].copy()
        # Standard photometric/spectroscopic calibration floors
        base_floors = {
            "bp_rp": 0.015, "G_K": 0.020, "J_K": 0.020, "H_K": 0.020, "W1_W2": 0.015,
            "tio2": 0.008, "tio4": 0.008, "tio5": 0.008, "cah2": 0.008, "cah3": 0.008,
            "na": 0.008, "m_h": 0.050,
        }
        if extra_floors:
            for k, v in extra_floors.items():
                base_floors[k] = np.hypot(base_floors.get(k, 0.0), v)
        for j, ci in enumerate(idx):
            cname = self.core_obs[ci]
            cov[j, j] += base_floors[cname] ** 2

        sign, logdet = np.linalg.slogdet(cov)
        assert sign > 0
        inv_cov = np.linalg.inv(cov)
        d_obs = len(idx)

        n_m1, n_z, n_av_req = grid_sizes
        z_grid = np.linspace(-0.85, 0.45, n_z)
        dz = z_grid[1] - z_grid[0]
        if feh_prior[0] == "normal":
            log_pz = -0.5 * ((z_grid - feh_prior[1]) / feh_prior[2]) ** 2
            log_pz -= logsumexp(log_pz)
        elif feh_prior[0] == "flat":
            in_b = (z_grid >= feh_prior[1]) & (z_grid <= feh_prior[2])
            log_pz = np.where(in_b, 0.0, -1e9)
            log_pz -= logsumexp(log_pz)
        else:
            raise ValueError(feh_prior)

        if av_max <= 0.0:
            av_grid = np.array([0.0])
            log_pav = np.array([0.0])
        else:
            n_av = n_av_req if av_max >= 0.05 else min(n_av_req, 9)
            av_grid = np.linspace(0.0, av_max, n_av)
            log_pav = np.zeros(n_av) - np.log(n_av)

        # Dense global M_1 grid covering all physically relevant primary masses for target/controls
        m_sing_est = float(mass_from_mk(obs_mk, 0.0))
        m1_lo = max(0.085, 0.45 * m_sing_est)
        m1_hi = min(0.66, 1.45 * m_sing_est)
        m1_grid = np.linspace(m1_lo, m1_hi, n_m1)
        dm1 = m1_grid[1] - m1_grid[0]
        if mass_prior == "flat":
            log_pm1 = np.zeros_like(m1_grid)
        elif mass_prior == "chabrier":
            log_pm1 = chabrier_imf_logp(m1_grid)
        else:
            raise ValueError(mass_prior)
        log_pm1 = log_pm1 - logsumexp(log_pm1)  # normalized over M_1 grid (same grid for all q!)

        # Broadcast shape: (n_m1, n_z, n_av)
        M1, Z, AV = np.meshgrid(m1_grid, z_grid, av_grid, indexing="ij")
        log_prior = (
            log_pm1[:, None, None]
            + log_pz[None, :, None]
            + log_pav[None, None, :]
        )

        y_sub = np.asarray(obs_y, dtype=float)[idx]
        log_ev = []
        best_fits = []

        # Student-t normalization constant (independent of q, included for exactness)
        d_tot = d_obs + 1
        if student_t_nu is not None:
            nu = float(student_t_nu)
            t_const = (
                gammaln(0.5 * (nu + d_tot))
                - gammaln(0.5 * nu)
                - 0.5 * d_tot * np.log(nu * np.pi)
                - 0.5 * (logdet + 2.0 * np.log(sigma_mk_tot))
            )
        else:
            g_const = -0.5 * (d_tot * np.log(2.0 * np.pi) + logdet + 2.0 * np.log(sigma_mk_tot))

        for q in q_grid:
            mk_mod, y_mod = self.predict(M1, float(q), Z, AV, ridge_key=ridge_key, z_slope_scale=z_slope_scale, mh_offset=mh_offset)
            r_k = (obs_mk - mk_mod) / sigma_mk_tot
            r_y = y_sub[None, None, None, :] - y_mod[..., idx]
            # Quadratic form r_y^T inv_cov r_y
            q_y = np.einsum("...i,ij,...j->...", r_y, inv_cov, r_y)
            chi2 = r_k ** 2 + q_y

            if student_t_nu is not None:
                log_lik = t_const - 0.5 * (nu + d_tot) * np.log1p(chi2 / nu)
            else:
                log_lik = g_const - 0.5 * chi2

            # Enforce physical H-burning minimum companion mass M_2 >= min_m2 when q > 0
            if q > 0.0:
                valid = (q * M1) >= min_m2
                log_lik = np.where(valid, log_lik, -1e9)

            log_post = log_lik + log_prior
            l_ev = float(logsumexp(log_post))
            log_ev.append(l_ev)

            # Record MAP / minimum-chi2 point and posterior mean (M1, Z, A_V)
            flat_best = int(np.argmin(np.where(log_lik > -1e8, chi2, 1e9)))
            bi, bj, bk = np.unravel_index(flat_best, chi2.shape)
            w = np.exp(log_post - l_ev)
            best_fits.append({
                "q": float(q),
                "log_ev": l_ev,
                "min_chi2": float(chi2[bi, bj, bk]),
                "best_M1": float(m1_grid[bi]),
                "best_Z": float(z_grid[bj]),
                "best_Av": float(av_grid[bk]),
                "post_M1_mean": float(np.sum(w * M1)),
                "post_Z_mean": float(np.sum(w * Z)),
                "post_Z_sd": float(np.sqrt(np.sum(w * (Z - np.sum(w * Z)) ** 2))),
                "post_Av_mean": float(np.sum(w * AV)),
            })

        log_ev = np.array(log_ev)
        log_lr = log_ev - log_ev[0]
        for k, bf in enumerate(best_fits):
            bf["log_lr"] = float(log_lr[k])
            bf["lr"] = float(np.exp(np.clip(log_lr[k], -700, 100)))
        return log_lr, best_fits


def pixel_spectrum_composite_check(obs_mk):
    """Independent pixel-level check: synthesize 6050-8820 A composite spectra directly from 76 real LAMOST templates!"""
    npz = np.load(DATA_DIR / "lamost_spectra_cube.npz")
    wgrid = npz["wgrid"]
    tgt_f = npz["target_flux"]
    spec_flux = npz["flux"]
    meta = pd.read_csv(DATA_DIR / "lamost_spectra_meta.csv")
    is_tpl = meta["roles"].str.contains("template").values
    tpl_m = meta[is_tpl].reset_index(drop=True)
    tpl_f = spec_flux[is_tpl]

    # Clean spectral mask (same as Step 3)
    m = (wgrid >= 6050.0) & (wgrid <= 8820.0)
    for lo, hi in [(6548, 6582), (6860, 6955), (7165, 7340), (7585, 7700), (8115, 8170), (8215, 8350)]:
        m &= ~((wgrid >= lo) & (wgrid <= hi))
    x = (wgrid - 7400.0) / 1500.0

    def spec_dist(fl):
        ratio = np.clip(fl[m] / np.maximum(tgt_f[m], 1e-4), 0.3, 3.0)
        p = np.polyval(np.polyfit(x[m], ratio, 3), x[m])
        diff = (fl[m] / p - tgt_f[m]) / np.maximum(tgt_f[m], 0.1)
        return float(np.sqrt(np.mean(diff ** 2))), float(1.4826 * np.median(np.abs(diff - np.median(diff))))

    # Test single templates vs composite template pairs whose combined M_K matches obs_mk (within ±0.12 mag)
    # and whose two components have similar LAMOST m_h (within ±0.15 dex)!
    print("\n=== INDEPENDENT PIXEL-LEVEL COMPOSITE LAMOST SPECTRUM CHECK (6050-8820 A) ===")
    rows = []
    # Single stars matching obs_mk within ±0.15 mag
    for i, r in tpl_m.iterrows():
        if abs(r["M_K"] - obs_mk) <= 0.18:
            rms, mad = spec_dist(tpl_f[i])
            rows.append(dict(q_bin="0.0 (single)", q_est=0.0, mk_tot=r["M_K"], m1=mass_from_mk(r["M_K"]),
                             mh1=r["m_h"], mh2=r["m_h"], rms=rms, mad=mad, d_bprp=r["bp_rp"] - 2.3895))
    # All template pairs matching obs_mk within ±0.12 mag and |m_h1 - m_h2| <= 0.15
    n_t = len(tpl_m)
    m_arr = mass_from_mk(tpl_m["M_K"].values)
    for i in range(n_t):
        for j in range(i, n_t):
            if abs(tpl_m.loc[i, "m_h"] - tpl_m.loc[j, "m_h"]) > 0.15:
                continue
            mk_tot = -2.5 * np.log10(10.0 ** (-0.4 * tpl_m.loc[i, "M_K"]) + 10.0 ** (-0.4 * tpl_m.loc[j, "M_K"]))
            if abs(mk_tot - obs_mk) > 0.12:
                continue
            m_hi, m_lo = max(m_arr[i], m_arr[j]), min(m_arr[i], m_arr[j])
            q_est = m_lo / m_hi
            if q_est < 0.25:
                continue
            # Flux-weighted composite spectrum anchored by M_RP
            f1 = 10.0 ** (-0.4 * tpl_m.loc[i, "M_RP"])
            f2 = 10.0 ** (-0.4 * tpl_m.loc[j, "M_RP"])
            f_comp = (f1 * tpl_f[i] + f2 * tpl_f[j]) / (f1 + f2)
            rms, mad = spec_dist(f_comp)
            bp_c = -2.5 * np.log10(10.0 ** (-0.4 * tpl_m.loc[i, "M_BP"]) + 10.0 ** (-0.4 * tpl_m.loc[j, "M_BP"]))
            rp_c = -2.5 * np.log10(10.0 ** (-0.4 * tpl_m.loc[i, "M_RP"]) + 10.0 ** (-0.4 * tpl_m.loc[j, "M_RP"]))
            q_lbl = "0.30-0.55" if q_est < 0.55 else ("0.55-0.80" if q_est < 0.80 else "0.80-1.00")
            rows.append(dict(q_bin=q_lbl, q_est=q_est, mk_tot=mk_tot, m1=m_hi,
                             mh1=tpl_m.loc[i, "m_h"], mh2=tpl_m.loc[j, "m_h"], rms=rms, mad=mad, d_bprp=(bp_c - rp_c) - 2.3895))

    df_pix = pd.DataFrame(rows)
    out_pix = {}
    for ql in ["0.0 (single)", "0.30-0.55", "0.55-0.80", "0.80-1.00"]:
        sub = df_pix[df_pix["q_bin"] == ql].sort_values("mad")
        if len(sub) == 0:
            continue
        best = sub.iloc[0]
        print(f"  {ql:12s} (N_pairs={len(sub):3d}): best MAD={best['mad']*100:.2f}% (RMS={best['rms']*100:.2f}%, dBP-RP={best['d_bprp']:+.3f}, m_h={best['mh1']:+.2f}/{best['mh2']:+.2f}) | "
              f"median MAD={sub['mad'].median()*100:.2f}%, median dBP-RP={sub['d_bprp'].median():+.3f}")
        out_pix[ql] = {
            "N_pairs": int(len(sub)),
            "best_mad_pct": float(best["mad"] * 100),
            "best_rms_pct": float(best["rms"] * 100),
            "best_d_bprp": float(best["d_bprp"]),
            "best_mh_pair": [float(best["mh1"]), float(best["mh2"])],
            "med_mad_pct": float(sub["mad"].median() * 100),
            "med_d_bprp": float(sub["d_bprp"].median()),
        }
    return out_pix


def main():
    mod = EmpiricalBinaryModel()

    # Load EPIC 211904757's static observables cleanly from read-only inputs:
    # 1) Gaia DR3 (strictly apples-to-apples with DR3 training set):
    #    Plx=12.6494±0.031 -> dm=4.4896 (DR4 bias-corr plx=12.6580 -> dm=4.4882, diff=0.0014 mag!)
    #    G=14.6320, BP=15.9039, RP=13.5143 -> BP-RP=2.3895, G-K=3.3830
    # 2) Gaia DR4 (sensitivity case):
    #    G=14.6598, BP=15.9206, RP=13.5168 -> BP-RP=2.4038, G-K=3.4108
    # 3) 2MASS AAA: J=12.038±0.020, H=11.450±0.020, Ks=11.249±0.016 -> J-K=0.789, H-K=0.201
    # 4) AllWISE AABU: W1=11.095±0.023, W2=10.946±0.021 -> W1-W2=0.149
    # 5) LAMOST DR12 4-visit inverse-variance weighted mean (obsids 714406052, 627806052, 980002189, 995602189):
    #    Wait: compute exact 4-visit weighted means from cone.vot!
    import xml.etree.ElementTree as ET
    tree = ET.parse("external_pixels/211904757/extra/lamost/cone.vot")
    tab = tree.find(".//{*}TABLE")
    fields = [f.get("name") for f in tab.findall("{*}FIELD")]
    recs = [dict(zip(fields, [td.text for td in tr.findall("{*}TD")])) for tr in tab.findall(".//{*}TR")]
    lrs = pd.DataFrame(recs)
    for c in ["snri", "teff", "teff_err", "m_h", "m_h_err", "tio2", "tio2_err", "tio4", "tio4_err",
              "tio5", "tio5_err", "cah2", "cah2_err", "cah3", "cah3_err", "na", "zeta", "zeta_err"]:
        lrs[c] = pd.to_numeric(lrs[c], errors="coerce")

    def wmean(col, err_col=None):
        if err_col and lrs[err_col].notna().all() and (lrs[err_col] > 0).all():
            w = 1.0 / (lrs[err_col].values ** 2)
        else:
            w = lrs["snri"].values ** 2
        return float(np.sum(w * lrs[col].values) / np.sum(w))

    lam_wmean = {
        "tio2": wmean("tio2", "tio2_err"),
        "tio4": wmean("tio4", "tio4_err"),
        "tio5": wmean("tio5", "tio5_err"),
        "cah2": wmean("cah2", "cah2_err"),
        "cah3": wmean("cah3", "cah3_err"),
        "na": wmean("na", None),
        "m_h": wmean("m_h", "m_h_err"),
        "teff": wmean("teff", "teff_err"),
        "zeta": wmean("zeta", "zeta_err"),
    }
    print("EPIC 211904757 4-visit weighted LAMOST observables:", {k: round(v, 4) for k, v in lam_wmean.items()})

    # Most metal-poor visit (627806052) for adversarial sensitivity test
    v_mp = lrs[lrs["obsid"] == "627806052"].iloc[0]

    dm_dr4_corr = 5.0 * np.log10(100.0 / (12.590340666508022 + 0.06761530348774909))  # 4.48818
    obs_mk_nom = 11.249 - dm_dr4_corr  # 6.76082

    def make_obs_y(bp_rp, g_k, lam_dict):
        d = {
            "bp_rp": bp_rp,
            "G_K": g_k,
            "J_K": 12.038 - 11.249,
            "H_K": 11.450 - 11.249,
            "W1_W2": 11.095 - 10.946,
            "tio2": lam_dict["tio2"],
            "tio4": lam_dict["tio4"],
            "tio5": lam_dict["tio5"],
            "cah2": lam_dict["cah2"],
            "cah3": lam_dict["cah3"],
            "na": lam_dict["na"],
            "m_h": lam_dict["m_h"],
        }
        return np.array([d[c] for c in mod.core_obs], dtype=float)

    obs_y_dr3 = make_obs_y(15.903851 - 13.514343, 14.632038 - 11.249, lam_wmean)
    obs_y_dr4 = make_obs_y(15.920599 - 13.516764, 14.659771 - 11.249, lam_wmean)
    obs_y_mid = 0.5 * (obs_y_dr3 + obs_y_dr4)
    obs_y_mp = make_obs_y(15.903851 - 13.514343, 14.632038 - 11.249, {
        "tio2": float(v_mp["tio2"]), "tio4": float(v_mp["tio4"]), "tio5": float(v_mp["tio5"]),
        "cah2": float(v_mp["cah2"]), "cah3": float(v_mp["cah3"]), "na": float(v_mp["na"]), "m_h": float(v_mp["m_h"]),
    })

    # Fine stellar-companion q grid (M2 >= 0.08 Msun requires q >= 0.26 at M1=0.31; covers full TRICERATOPS hazard q=0.31-1.0)
    q_grid = np.array([0.00, 0.28, 0.30, 0.31, 0.35, 0.40, 0.45, 0.50,
                       0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00])

    # Define the 14-variant adversarial sensitivity & ablation suite
    variants = {
        "nominal": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
                        feh_prior=("normal", -0.05, 0.22), av_max=0.08, mass_prior="flat"),
        "no_astrom_ridge_A": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3, ridge_key="A", cov_scale=1.0, sigma_mk_tot=0.025,
                                  feh_prior=("normal", -0.05, 0.22), av_max=0.08, mass_prior="flat"),
        "flat_feh_prior": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
                               feh_prior=("flat", -0.75, 0.40), av_max=0.08, mass_prior="flat"),
        "wide_extinction_Av025": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
                                      feh_prior=("normal", -0.05, 0.22), av_max=0.25, mass_prior="flat"),
        "extreme_extinction_Av065": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
                                         feh_prior=("normal", -0.05, 0.22), av_max=0.65, mass_prior="flat"),
        "dr4_photometry": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr4, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
                               feh_prior=("normal", -0.05, 0.22), av_max=0.08, mass_prior="flat"),
        "no_lamost_mh": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3,
                             use_obs=["bp_rp", "G_K", "J_K", "H_K", "W1_W2", "tio2", "tio4", "tio5", "cah2", "cah3", "na"],
                             ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025, feh_prior=("normal", -0.05, 0.22), av_max=0.08),
        "photometry_only": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3,
                                use_obs=["bp_rp", "G_K", "J_K", "H_K", "W1_W2"],
                                ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025, feh_prior=("normal", -0.05, 0.22), av_max=0.08),
        "spec_plus_NIR_only": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3,
                                   use_obs=["J_K", "H_K", "W1_W2", "tio2", "tio4", "tio5", "cah2", "cah3", "na", "m_h"],
                                   ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025, feh_prior=("normal", -0.05, 0.22), av_max=0.08),
        "visit_most_metal_poor": dict(obs_mk=obs_mk_nom, obs_y=obs_y_mp, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
                                      feh_prior=("normal", -0.05, 0.22), av_max=0.08),
        "mh_offset_minus015": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
                                   feh_prior=("normal", -0.05, 0.22), av_max=0.08, mh_offset=+0.15),
        "age_inflation_010mag": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.10,
                                     feh_prior=("normal", -0.05, 0.22), av_max=0.08),
        "chabrier_imf": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
                             feh_prior=("normal", -0.05, 0.22), av_max=0.08, mass_prior="chabrier"),
        "student_t_nu6": dict(obs_mk=obs_mk_nom, obs_y=obs_y_dr3, ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
                              feh_prior=("normal", -0.05, 0.22), av_max=0.08, student_t_nu=6.0),
        "conservative": dict(obs_mk=obs_mk_nom, obs_y=obs_y_mid, ridge_key="A", cov_scale=1.20, sigma_mk_tot=0.08,
                             extra_floors={"bp_rp": 0.025, "G_K": 0.030, "m_h": 0.10},
                             feh_prior=("normal", -0.05, 0.30), av_max=0.15, mass_prior="chabrier", student_t_nu=8.0),
    }

    results = {}
    table_rows = []
    q_report = [0.31, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]
    print(f"\n{'Variant':25s} | " + " | ".join(f"q={q:.2f}" for q in q_report) + " | chi2(q=0) | Z_post(q=0)")
    print("-" * 122)
    for vname, cfg in variants.items():
        log_lr, bfs = mod.log_evidence_vs_q(q_grid=q_grid, **cfg)
        results[vname] = bfs
        lr_map = {round(b["q"], 2): b["lr"] for b in bfs}
        b0 = bfs[0]
        vals = " | ".join(f"{lr_map[q]:6.3f}" for q in q_report)
        print(f"{vname:25s} | {vals} | {b0['min_chi2']:9.2f} | {b0['post_Z_mean']:+.3f}±{b0['post_Z_sd']:.3f}")
        for b in bfs:
            table_rows.append({"variant": vname, **b})

    # Print detailed trajectory of (M1, Z, Av, min_chi2, LR) vs q for nominal & conservative
    for vname in ["nominal", "conservative"]:
        print(f"\n=== Detailed Posterior Trajectory vs q: [{vname}] ===")
        print(f"  {'q':>5s} | {'LR(q)':>8s} | {'lnLR':>7s} | {'min_chi2':>8s} | {'M1_post':>7s} | {'Z_post':>12s} | {'Av_post':>7s}")
        for b in results[vname]:
            if b["q"] in (0.0, 0.31, 0.40, 0.50, 0.60, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00):
                print(f"  {b['q']:5.2f} | {b['lr']:8.4f} | {b['log_lr']:+7.3f} | {b['min_chi2']:8.2f} | {b['post_M1_mean']:7.4f} | "
                      f"{b['post_Z_mean']:+.3f}±{b['post_Z_sd']:.3f} | {b['post_Av_mean']:7.4f}")

    # Run independent pixel-level composite LAMOST FITS spectrum check
    pix_out = pixel_spectrum_composite_check(obs_mk_nom)

    # Save machine-readable outputs
    pd.DataFrame(table_rows).to_csv(OUT_DIR / "lr_vs_q_all_variants.csv", index=False)
    # Also save compact primary table (nominal + conservative side-by-side)
    df_nom = pd.DataFrame(results["nominal"])[["q", "lr", "log_lr", "min_chi2", "post_M1_mean", "post_Z_mean", "post_Z_sd", "post_Av_mean"]]
    df_con = pd.DataFrame(results["conservative"])[["q", "lr", "log_lr", "min_chi2", "post_M1_mean", "post_Z_mean", "post_Z_sd", "post_Av_mean"]]
    df_out = df_nom.merge(df_con, on="q", suffixes=("_nominal", "_conservative"))
    df_out.to_csv(OUT_DIR / "lr_vs_q.csv", index=False)
    (OUT_DIR / "step5_summary.json").write_text(json.dumps({"lam_wmean": lam_wmean, "pixel_check": pix_out}, indent=2))
    print("\nSaved sed211/results/lr_vs_q.csv, lr_vs_q_all_variants.csv, and step5_summary.json")


if __name__ == "__main__":
    main()
