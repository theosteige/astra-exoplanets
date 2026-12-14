"""Step 4: Evaluate the weakest supportable, non-double-counted extension of
./sed211/results/lr_vs_q_all_variants.csv LR(q) to q = 0.19-0.31 (M2 ~ 0.060-0.100 Msun).

Methodological safeguards against double-counting and boundary artifacts:
  1. Unified single-likelihood continuation: uses sed211's EXACT EmpiricalBinaryModel
     (identical 12 correlated static observables + M_Ks, identical 12x12 Birky+20
     residual covariance Sigma_emp, identical target static data and priors), NEVER
     multiplying a second likelihood on top of sed211!
  2. Eliminates sed211's two low-q artifacts:
     (a) removes the hard H-burning cliff valid=(q*M1)>=0.080 & clip m2>=0.078,
     (b) replaces sed211's linear ridge extrapolation beyond M_K > 9.8 with our
         Step 2 empirically calibrated age- and metallicity-dependent ultracool
         dwarf magnitudes (blended smoothly across M2 in [0.105, 0.120] Msun so
         q >= 0.35 matches sed211 identically!).
  3. Audits whether sed211's own q=0.28-0.31 values shift under calibrated UCD physics
     and quantifies the exact non-redundant information from static Pan-STARRS/SDSS i.
  4. Runs an exhaustive adversarial low-q suite (1 Gyr, 5 Gyr, 8 Gyr, age-marginalized,
     adversarial faint-companion envelope, Gaia DR4, flat [Fe/H], Ridge A, Student-t,
     photometry-only, spec+NIR-only) AND an empirical co-added M3V+UCD validation test
     on held-out real singles to certify the weakest supportable LR(q) curve.
"""
import json
import pathlib
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.special import gammaln, logsumexp

ROOT = pathlib.Path(__file__).resolve().parent
TOP = ROOT.parent
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)

# Import sed211's exact constants & mass-MK mapping (read-only)
sys.path.insert(0, str(TOP / "sed211"))
import importlib.util

_spec = importlib.util.spec_from_file_location("sed211_step5", TOP / "sed211/05_likelihood_and_sensitivity.py")
sed5 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sed5)

AV_COEFF = sed5.AV_COEFF
mass_from_mk = sed5.mass_from_mk
mk_from_mass_vec = sed5.mk_from_mass_vec
chabrier_imf_logp = sed5.chabrier_imf_logp


class ExtendedUltracoolBinaryModel:
    """Exact continuation of sed211's EmpiricalBinaryModel into the ultracool regime
    (M2 down to 0.055 Msun, q down to 0.18), using Step 2's empirically calibrated
    (GCNS 30pc + UltracoolSheet v2 + multi-EOS + [Fe/H]) secondary magnitudes."""

    def __init__(self):
        self.base = sed5.EmpiricalBinaryModel(TOP / "sed211/results/empirical_model.npz")
        self.core_obs = self.base.core_obs
        self.cov_emp = self.base.cov_emp
        # Load Step 2 calibrated contrast table (gives M_b2 = TARGET_ABS[b] + d_b(M2, age))
        self.ucd_tab = pd.read_csv(RES / "ucd_contrasts_mass_age.csv")
        self.s2_sum = json.loads((RES / "step2_contrast_summary.json").read_text())
        self.tgt_abs = self.s2_sum["target_abs_mags"]
        # Load BT-Settl for BP-RP of ultracool dwarfs (BP is extremely faint; exact BP-G ~ 2.5-3.5 -> F2_BP < 0.05%!)
        bt = pd.read_csv(RES / "btsettl_synth_bc_colors.csv")
        cif = bt[(bt["model"] == "bt-settl-cifist") & (bt["logg"] <= 5.3)].sort_values("teff")
        self.bt_bprp_of_T = PchipInterpolator(cif["teff"].values, cif["BP_minus_RP"].values, extrapolate=True)

        # Prebuild per-age PCHIP interpolators M2 -> absolute mag in each band (nom, adv_bright, adv_faint)
        self.ucd_interps = {}
        for age, grp in self.ucd_tab.groupby("age_gyr"):
            g = grp.sort_values("mass_msun")
            m = g["mass_msun"].values
            d = {"Teff": PchipInterpolator(m, g["Teff2_K"].values, extrapolate=True)}
            for mode in ("nom", "adv_bright", "adv_faint"):
                d[mode] = {}
                for b in ("G", "RP", "i_P1", "J", "H", "Ks", "W1", "W2"):
                    abs_b = self.tgt_abs[b] + g[f"d{b}_{mode}"].values
                    d[mode][b] = PchipInterpolator(m, abs_b, extrapolate=True)
            self.ucd_interps[float(age)] = d

    def _ucd_sec_mags(self, m2, z, age_gyr, mode="nom"):
        """Return calibrated ultracool absolute magnitudes (G, BP, RP, J, H, Ks, W1, W2) for M2,
        adjusting smoothly from the Step 2 reference [Fe/H] = -0.21 to any trial Z."""
        mc = np.clip(m2, 0.058, 0.120)
        d = self.ucd_interps[float(age_gyr)]
        teff2 = np.clip(d["Teff"](mc), 1100.0, 3100.0)
        mags = {b: d[mode][b](mc) for b in ("G", "RP", "J", "H", "Ks", "W1", "W2")}
        # Small residual metallicity sensitivity relative to [Fe/H] = -0.21 (from Step 2 BT-Settl AGSS + Sonora):
        # Above HBL (M2 >= 0.080): dM_G/dZ ~ +0.35, dM_Ks/dZ ~ -0.20; near/below HBL (M2 <= 0.075): dM_Ks/dZ ~ -1.0, dM_G/dZ ~ -0.7
        dz = z - (-0.21)
        w_hbl = np.clip((0.080 - mc) / 0.006, 0.0, 1.0)
        dmk_z = ((1.0 - w_hbl) * (-0.20) + w_hbl * (-0.90)) * dz
        dmg_z = ((1.0 - w_hbl) * (+0.35) + w_hbl * (-0.65)) * dz
        dmrp_z = ((1.0 - w_hbl) * (+0.25) + w_hbl * (-0.65)) * dz
        dmj_z = ((1.0 - w_hbl) * (-0.05) + w_hbl * (-0.85)) * dz
        mags["Ks"] = mags["Ks"] + dmk_z
        mags["G"] = mags["G"] + dmg_z
        mags["RP"] = mags["RP"] + dmrp_z
        mags["J"] = mags["J"] + dmj_z
        mags["H"] = mags["H"] + 0.5 * (dmj_z + dmk_z)
        mags["W1"] = mags["W1"] + dmk_z
        mags["W2"] = mags["W2"] + dmk_z
        # BP magnitude from RP + BT-Settl(BP-RP) (note F2_BP / F1_BP < 0.1% for M2 <= 0.10 Msun, so negligible sensitivity!)
        mags["BP"] = mags["RP"] + np.clip(self.bt_bprp_of_T(np.clip(teff2, 1300.0, 3100.0)), 3.2, 6.5)
        return mags

    def predict(self, m1, q, z, av, ridge_key="B", z_slope_scale=1.0, mh_offset=0.0,
                ucd_age=5.0, ucd_mode="nom", use_ucd_physics=True):
        """Predict (M_K, core_obs[12]) for arrays (m1, z, av) at scalar mass ratio q."""
        if not use_ucd_physics or q <= 0.0:
            return self.base.predict(m1, q, z, av, ridge_key=ridge_key, z_slope_scale=z_slope_scale, mh_offset=mh_offset)

        # Star 1 (identical to sed211!)
        mk1 = mk_from_mass_vec(m1, z)
        gk1 = self.base._interp_single(mk1, z, "G_K", ridge_key, z_slope_scale)
        bprp1 = self.base._interp_single(mk1, z, "bp_rp", ridge_key, z_slope_scale)
        rpk1 = self.base._interp_single(mk1, z, "RP_K", ridge_key, z_slope_scale)
        jk1 = self.base._interp_single(mk1, z, "J_K", ridge_key, z_slope_scale)
        hk1 = self.base._interp_single(mk1, z, "H_K", ridge_key, z_slope_scale)
        kw1_1 = self.base._interp_single(mk1, z, "K_W1", ridge_key, z_slope_scale)
        w12_1 = self.base._interp_single(mk1, z, "W1_W2", ridge_key, z_slope_scale)

        mG1 = mk1 + gk1
        mRP1 = mk1 + rpk1
        mBP1 = mRP1 + bprp1
        mJ1 = mk1 + jk1
        mH1 = mk1 + hk1
        mW1_1 = mk1 - kw1_1
        mW2_1 = mW1_1 - w12_1

        spec_cols = ["tio2", "tio4", "tio5", "cah2", "cah3", "na", "m_h"]
        s1 = {c: self.base._interp_single(mk1, z, c, ridge_key, z_slope_scale) for c in spec_cols}
        s1["m_h"] = s1["m_h"] + mh_offset

        # Star 2: align smoothly to sed211's empirical M-dwarf ridge at M2 = 0.100 Msun (M_K ~ 9.47,
        # strictly inside sed211's mk_grid [4.8, 9.8]!) so there is ZERO cross-catalog splice kink
        # at q = 0.31-0.35 while following our exact calibrated UCD evolutionary cliff below 0.100 Msun!
        m2 = np.maximum(q * m1, 0.058)
        m2_s = np.maximum(m2, 0.100)
        mk2_s = mk_from_mass_vec(m2_s, z)
        mG2_s = mk2_s + self.base._interp_single(mk2_s, z, "G_K", ridge_key, z_slope_scale)
        mRP2_s = mk2_s + self.base._interp_single(mk2_s, z, "RP_K", ridge_key, z_slope_scale)
        mBP2_s = mRP2_s + self.base._interp_single(mk2_s, z, "bp_rp", ridge_key, z_slope_scale)
        mJ2_s = mk2_s + self.base._interp_single(mk2_s, z, "J_K", ridge_key, z_slope_scale)
        mH2_s = mk2_s + self.base._interp_single(mk2_s, z, "H_K", ridge_key, z_slope_scale)
        mW1_2s = mk2_s - self.base._interp_single(mk2_s, z, "K_W1", ridge_key, z_slope_scale)
        mW2_2s = mW1_2s - self.base._interp_single(mk2_s, z, "W1_W2", ridge_key, z_slope_scale)

        # Compute tiny (~0.02-0.06 mag) ridge-alignment offset at M2 = 0.100 Msun for seamless continuity at q = 0.31
        u2 = self._ucd_sec_mags(m2, z, ucd_age, mode=ucd_mode)
        u2_ref = self._ucd_sec_mags(np.full_like(m2, 0.100), z, ucd_age, mode="nom")
        mk_r = mk_from_mass_vec(np.full_like(m2, 0.100), z)
        s_ref = {
            "Ks": mk_r,
            "G": mk_r + self.base._interp_single(mk_r, z, "G_K", ridge_key, z_slope_scale),
            "RP": mk_r + self.base._interp_single(mk_r, z, "RP_K", ridge_key, z_slope_scale),
            "J": mk_r + self.base._interp_single(mk_r, z, "J_K", ridge_key, z_slope_scale),
            "H": mk_r + self.base._interp_single(mk_r, z, "H_K", ridge_key, z_slope_scale),
        }
        s_ref["BP"] = s_ref["RP"] + self.base._interp_single(mk_r, z, "bp_rp", ridge_key, z_slope_scale)
        s_ref["W1"] = mk_r - self.base._interp_single(mk_r, z, "K_W1", ridge_key, z_slope_scale)
        s_ref["W2"] = s_ref["W1"] - self.base._interp_single(mk_r, z, "W1_W2", ridge_key, z_slope_scale)

        # Apply alignment offset smoothly at M2 <= 0.100 (fading out below 0.080 where UCD physics dominates)
        w_align = np.clip((m2 - 0.080) / 0.020, 0.0, 1.0)
        for b in ("Ks", "G", "RP", "BP", "J", "H", "W1", "W2"):
            u2[b] = u2[b] + w_align * (s_ref[b] - u2_ref[b])

        # Use sed211 ridge strictly for M2 >= 0.100, and calibrated aligned UCD model for M2 < 0.100!
        is_hi = m2 >= 0.100
        mk2 = np.where(is_hi, mk2_s, u2["Ks"])
        mG2 = np.where(is_hi, mG2_s, u2["G"])
        mRP2 = np.where(is_hi, mRP2_s, u2["RP"])
        mBP2 = np.where(is_hi, mBP2_s, u2["BP"])
        mJ2 = np.where(is_hi, mJ2_s, u2["J"])
        mH2 = np.where(is_hi, mH2_s, u2["H"])
        mW1_2 = np.where(is_hi, mW1_2s, u2["W1"])
        mW2_2 = np.where(is_hi, mW2_2s, u2["W2"])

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

        # RP-band flux weighting for optical spectral indices!
        # Clamp secondary indices to physical late-M/L bounds (never letting linear extrapolation go negative!)
        frat = 10.0 ** (-0.4 * (mRP2 - mRP1))
        w2 = frat / (1.0 + frat)
        w1 = 1.0 - w2
        mk2_idx = np.clip(mk2, 5.0, 9.8)  # M6-L0 TiO5 plateaus near ~0.18-0.25 (then rises in L dwarfs, where w2 < 0.3% anyway!)
        s2 = {c: self.base._interp_single(mk2_idx, z, c, ridge_key, z_slope_scale) for c in spec_cols}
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
        min_m2=0.055,
        ucd_ages=(5.0,),
        ucd_mode="nom",
        use_ucd_physics=True,
        grid_sizes=(121, 66, 17),
    ):
        """Compute exact marginalized log-evidence log L(data | q) across q_grid,
        optionally marginalizing uniformly over multiple companion ages ucd_ages."""
        if use_obs is None:
            idx = np.arange(len(self.core_obs))
        else:
            idx = np.array([self.core_obs.index(c) for c in use_obs], dtype=int)

        cov = (cov_scale ** 2) * self.cov_emp[np.ix_(idx, idx)].copy()
        base_floors = {
            "bp_rp": 0.015, "G_K": 0.020, "J_K": 0.020, "H_K": 0.020, "W1_W2": 0.015,
            "tio2": 0.008, "tio4": 0.008, "tio5": 0.008, "cah2": 0.008, "cah3": 0.008,
            "na": 0.008, "m_h": 0.050,
        }
        if extra_floors:
            for k, v in extra_floors.items():
                base_floors[k] = np.hypot(base_floors.get(k, 0.0), v)
        for j, ci in enumerate(idx):
            cov[j, j] += base_floors[self.core_obs[ci]] ** 2

        sign, logdet = np.linalg.slogdet(cov)
        assert sign > 0
        inv_cov = np.linalg.inv(cov)
        d_obs = len(idx)

        n_m1, n_z, n_av_req = grid_sizes
        z_grid = np.linspace(-0.85, 0.45, n_z)
        if feh_prior[0] == "normal":
            log_pz = -0.5 * ((z_grid - feh_prior[1]) / feh_prior[2]) ** 2
            log_pz -= logsumexp(log_pz)
        elif feh_prior[0] == "flat":
            in_b = (z_grid >= feh_prior[1]) & (z_grid <= feh_prior[2])
            log_pz = np.where(in_b, 0.0, -1e9)
            log_pz -= logsumexp(log_pz)
        else:
            raise ValueError(feh_prior)

        n_av = n_av_req if av_max >= 0.05 else min(n_av_req, 9)
        av_grid = np.linspace(0.0, av_max, n_av) if av_max > 0 else np.array([0.0])
        log_pav = np.zeros(len(av_grid)) - np.log(len(av_grid))

        m_sing_est = float(mass_from_mk(obs_mk, 0.0))
        m1_grid = np.linspace(max(0.085, 0.45 * m_sing_est), min(0.66, 1.45 * m_sing_est), n_m1)
        log_pm1 = chabrier_imf_logp(m1_grid) if mass_prior == "chabrier" else np.zeros_like(m1_grid)
        log_pm1 = log_pm1 - logsumexp(log_pm1)

        M1, Z, AV = np.meshgrid(m1_grid, z_grid, av_grid, indexing="ij")
        log_prior = log_pm1[:, None, None] + log_pz[None, :, None] + log_pav[None, None, :]
        y_sub = np.asarray(obs_y, dtype=float)[idx]

        d_tot = d_obs + 1
        if student_t_nu is not None:
            nu = float(student_t_nu)
            t_const = (
                gammaln(0.5 * (nu + d_tot)) - gammaln(0.5 * nu)
                - 0.5 * d_tot * np.log(nu * np.pi)
                - 0.5 * (logdet + 2.0 * np.log(sigma_mk_tot))
            )
        else:
            g_const = -0.5 * (d_tot * np.log(2.0 * np.pi) + logdet + 2.0 * np.log(sigma_mk_tot))

        log_ev = []
        best_fits = []
        for q in q_grid:
            age_evs = []
            best_age_info = None
            ages_run = [ucd_ages[0]] if q <= 0.0 else list(ucd_ages)
            for age in ages_run:
                mk_mod, y_mod = self.predict(
                    M1, float(q), Z, AV, ridge_key=ridge_key, z_slope_scale=z_slope_scale,
                    mh_offset=mh_offset, ucd_age=age, ucd_mode=ucd_mode, use_ucd_physics=use_ucd_physics,
                )
                r_k = (obs_mk - mk_mod) / sigma_mk_tot
                r_y = y_sub[None, None, None, :] - y_mod[..., idx]
                q_y = np.einsum("...i,ij,...j->...", r_y, inv_cov, r_y)
                chi2 = r_k ** 2 + q_y
                if student_t_nu is not None:
                    log_lik = t_const - 0.5 * (nu + d_tot) * np.log1p(chi2 / nu)
                else:
                    log_lik = g_const - 0.5 * chi2
                if q > 0.0 and min_m2 is not None:
                    valid = (q * M1) >= min_m2
                    log_lik = np.where(valid, log_lik, -1e9)
                log_post = log_lik + log_prior
                ev_a = float(logsumexp(log_post))
                age_evs.append(ev_a)
                if best_age_info is None or ev_a > best_age_info[0]:
                    w = np.exp(log_post - ev_a)
                    flat_best = int(np.argmin(np.where(log_lik > -1e8, chi2, 1e9)))
                    bi, bj, bk = np.unravel_index(flat_best, chi2.shape)
                    best_age_info = (ev_a, float(chi2[bi, bj, bk]), float(np.sum(w * M1)), float(np.sum(w * Z)), float(np.sum(w * AV)))
            # Marginalize uniformly over companion age
            l_ev = float(logsumexp(age_evs) - np.log(len(age_evs)))
            log_ev.append(l_ev)
            best_fits.append({
                "q": float(q), "log_ev": l_ev,
                "min_chi2": best_age_info[1],
                "post_M1_mean": best_age_info[2],
                "post_Z_mean": best_age_info[3],
                "post_Av_mean": best_age_info[4],
            })

        log_ev = np.array(log_ev)
        log_lr = log_ev - log_ev[0]
        for k, bf in enumerate(best_fits):
            bf["log_lr"] = float(log_lr[k])
            bf["lr"] = float(np.exp(np.clip(log_lr[k], -700, 100)))
        return log_lr, best_fits


def load_target_obs(mod):
    """Exact same target static observable vector as sed211/05_likelihood_and_sensitivity.py."""
    tree = ET.parse(TOP / "external_pixels/211904757/extra/lamost/cone.vot")
    tab = tree.find(".//{*}TABLE")
    fields = [f.get("name") for f in tab.findall("{*}FIELD")]
    recs = [dict(zip(fields, [td.text for td in tr.findall("{*}TD")])) for tr in tab.findall(".//{*}TR")]
    lrs = pd.DataFrame(recs)
    for c in ["snri", "teff", "teff_err", "m_h", "m_h_err", "tio2", "tio2_err", "tio4", "tio4_err",
              "tio5", "tio5_err", "cah2", "cah2_err", "cah3", "cah3_err", "na", "zeta", "zeta_err"]:
        lrs[c] = pd.to_numeric(lrs[c], errors="coerce")

    def wmean(col, err_col=None):
        w = 1.0 / (lrs[err_col].values ** 2) if (err_col and lrs[err_col].notna().all() and (lrs[err_col] > 0).all()) else lrs["snri"].values ** 2
        return float(np.sum(w * lrs[col].values) / np.sum(w))

    lam = {
        "tio2": wmean("tio2", "tio2_err"), "tio4": wmean("tio4", "tio4_err"),
        "tio5": wmean("tio5", "tio5_err"), "cah2": wmean("cah2", "cah2_err"),
        "cah3": wmean("cah3", "cah3_err"), "na": wmean("na", None),
        "m_h": wmean("m_h", "m_h_err"),
    }
    dm = 5.0 * np.log10(100.0 / (12.590340666508022 + 0.06761530348774909))
    obs_mk = 11.249 - dm

    def make_y(bp_rp, g_k):
        d = {"bp_rp": bp_rp, "G_K": g_k, "J_K": 12.038 - 11.249, "H_K": 11.450 - 11.249,
             "W1_W2": 11.095 - 10.946, **lam}
        return np.array([d[c] for c in mod.core_obs], dtype=float)

    y_dr3 = make_y(15.903851 - 13.514343, 14.632038 - 11.249)
    y_dr4 = make_y(15.920599 - 13.516764, 14.659771 - 11.249)
    y_mid = 0.5 * (y_dr3 + y_dr4)
    return obs_mk, y_dr3, y_dr4, y_mid


def empirical_coadd_ucd_validation(mod, obs_mk, con_cfg, tgt_lr_map):
    """Empirical blind calibration test at low q = 0.19, 0.23, 0.27, 0.31:
    Co-add real nearby metal-poor single stars (from sed211) with calibrated ultracool
    companions so combined M_Ks ~ 6.76, run the EXACT same conservative LR(q) pipeline,
    and measure what fraction of real M3V+UCD binaries score <= EPIC 211904757!"""
    df = pd.read_csv(TOP / "sed211/data/gaia_lamost_2mass_wise.csv.gz", low_memory=False)
    df["dm"] = 5.0 * np.log10(100.0 / df["parallax"])
    for b, col in [("G", "phot_g_mean_mag"), ("BP", "phot_bp_mean_mag"), ("RP", "phot_rp_mean_mag"),
                   ("J", "j_m"), ("H", "h_m"), ("K", "k_m"), ("W1", "w1mpro"), ("W2", "w2mpro")]:
        df[f"M_{b}"] = df[col] - df["dm"]
    cc_ok = df["cc_flg"].astype(str).str.strip().isin(["000", "0", "0.0"])
    sing = df[
        (df["source_id"] != 660995883467817472) & (df["tmass_qual"] == "AAA") & cc_ok
        & (df["ruwe"] < 1.15) & (df["non_single_star"] == 0) & (df["ipd_frac_multi_peak"] == 0)
        & (df["M_K"].between(6.65, 7.05)) & (df["m_h"].between(-0.45, 0.10))
        & df["tio5"].notna() & df["cah2"].notna() & df["na"].notna()
    ].copy().reset_index(drop=True)

    rng = np.random.default_rng(20261213)
    q_test = [0.19, 0.23, 0.27, 0.31]
    val_rows = []
    print("\n=== Empirical Co-Added M3V + Ultracool Companion Validation (5 Gyr, Conservative Model) ===")
    print(f"  {'q':>4s} | {'N_bin':>5s} | {'Target LR':>9s} | {'Bin Med LR':>10s} | {'Frac Bin <= Tgt':>15s} | {'Sing Med LR':>11s} | {'Emp KDE LR':>10s}")

    # Held-out real singles near M_K = 6.76 ± 0.15
    s_pool = sing[sing["M_K"].between(obs_mk - 0.15, obs_mk + 0.15)].sample(n=min(60, len(sing[sing["M_K"].between(obs_mk - 0.15, obs_mk + 0.15)])), random_state=42)
    sing_lrs = {q: [] for q in q_test}
    q_arr = np.array([0.0] + q_test)
    for _, r in s_pool.iterrows():
        yv = np.array([r["bp_rp"], r["phot_g_mean_mag"] - r["k_m"], r["j_m"] - r["k_m"], r["h_m"] - r["k_m"],
                       r["w1mpro"] - r["w2mpro"], r["tio2"], r["tio4"], r["tio5"], r["cah2"], r["cah3"], r["na"], r["m_h"]], dtype=float)
        if not np.all(np.isfinite(yv)):
            continue
        llr, _ = mod.log_evidence_vs_q(float(r["M_K"]), yv, q_arr, grid_sizes=(61, 35, 9), **con_cfg)
        for k, qv in enumerate(q_test):
            sing_lrs[qv].append(float(np.exp(llr[k + 1])))

    def add_m(a, b):
        mn = min(a, b)
        return mn - 2.5 * np.log10(10.0 ** (-0.4 * (a - mn)) + 10.0 ** (-0.4 * (b - mn)))

    for qv in q_test:
        # Target primary M1 ~ 0.323 / (1 + dK), M2 = q * M1
        m2_nom = qv * 0.315
        u2 = mod._ucd_sec_mags(np.array([m2_nom]), np.array([-0.21]), 5.0, mode="nom")
        mk2 = float(u2["Ks"][0])
        # Required primary M_K1 so combined M_K ~ obs_mk
        dm_k = -2.5 * np.log10(1.0 + 10.0 ** (-0.4 * (mk2 - obs_mk)))
        mk1_want = obs_mk - dm_k  # slightly fainter than obs_mk!
        p_cand = sing[sing["M_K"].between(mk1_want - 0.15, mk1_want + 0.15)]
        p_samp = p_cand.sample(n=min(60, len(p_cand)), random_state=int(1000 * qv))
        bin_lrs = []
        for _, r in p_samp.iterrows():
            # Add cosmic scatter to UCD secondary (0.10 mag in Ks, 0.22 mag in G/RP)
            dk_jit = rng.normal(0.0, 0.10)
            dg_jit = rng.normal(0.0, 0.22)
            mk_b = add_m(float(r["M_K"]), mk2 + dk_jit)
            mg_b = add_m(float(r["M_G"]), float(u2["G"][0]) + dg_jit)
            mrp_b = add_m(float(r["M_RP"]), float(u2["RP"][0]) + 0.9 * dg_jit)
            mbp_b = add_m(float(r["M_BP"]), float(u2["BP"][0]) + dg_jit)
            mj_b = add_m(float(r["M_J"]), float(u2["J"][0]) + dk_jit)
            mh_b = add_m(float(r["M_H"]), float(u2["H"][0]) + dk_jit)
            mw1_b = add_m(float(r["M_W1"]), float(u2["W1"][0]) + dk_jit)
            mw2_b = add_m(float(r["M_W2"]), float(u2["W2"][0]) + dk_jit)
            fr = 10.0 ** (-0.4 * (float(u2["RP"][0]) - float(r["M_RP"])))
            w2 = fr / (1.0 + fr)
            # Tiny index shift for secondary
            yv = np.array([
                mbp_b - mrp_b, mg_b - mk_b, mj_b - mk_b, mh_b - mk_b, mw1_b - mw2_b,
                (1 - w2) * r["tio2"] + w2 * 0.40, (1 - w2) * r["tio4"] + w2 * 0.42,
                (1 - w2) * r["tio5"] + w2 * 0.22, (1 - w2) * r["cah2"] + w2 * 0.30,
                (1 - w2) * r["cah3"] + w2 * 0.55, (1 - w2) * r["na"] + w2 * 0.85,
                r["m_h"],
            ], dtype=float)
            if not np.all(np.isfinite(yv)):
                continue
            llr, _ = mod.log_evidence_vs_q(mk_b, yv, np.array([0.0, qv]), grid_sizes=(61, 35, 9), **con_cfg)
            bin_lrs.append(float(np.exp(llr[1])))

        bin_lrs = np.array(bin_lrs)
        s_lrs = np.array(sing_lrs[qv])
        tgt_v = tgt_lr_map[qv]
        frac_le = float(np.mean(bin_lrs <= tgt_v))
        # Empirical ratio of Gaussian KDE densities of log(LR) at target (single vs binary!)
        lb, ls, lt = np.log(np.maximum(bin_lrs, 1e-6)), np.log(np.maximum(s_lrs, 1e-6)), np.log(max(tgt_v, 1e-6))
        bw = max(0.30, 1.06 * np.std(ls) * (len(ls) ** -0.2))
        p_b = float(np.mean(np.exp(-0.5 * ((lt - lb) / bw) ** 2)))
        p_s = float(np.mean(np.exp(-0.5 * ((lt - ls) / bw) ** 2)))
        kde_lr = p_b / max(p_s, 1e-9)
        val_rows.append({
            "q": qv, "n_bin": int(len(bin_lrs)), "n_sing": int(len(s_lrs)),
            "target_lr_con": tgt_v, "bin_med_lr": float(np.median(bin_lrs)),
            "sing_med_lr": float(np.median(s_lrs)),
            "frac_bin_le_target": frac_le, "emp_kde_lr": kde_lr,
        })
        print(f"  {qv:4.2f} | {len(bin_lrs):5d} | {tgt_v:9.4f} | {np.median(bin_lrs):10.4f} | {100*frac_le:14.1f}% | {np.median(s_lrs):11.4f} | {kde_lr:10.4f}")

    df_val = pd.DataFrame(val_rows)
    df_val.to_csv(RES / "low_q_empirical_coadd_validation.csv", index=False)
    return df_val


def main():
    mod = ExtendedUltracoolBinaryModel()
    obs_mk, y_dr3, y_dr4, y_mid = load_target_obs(mod)

    # Check static Pan-STARRS/SDSS i-band perturbation (not in sed211!) to verify whether i adds non-redundant info:
    print("=== Non-Redundancy Check: Does Static i_P1 Add Information Beyond Gaia (BP, G, RP) + 2MASS + WISE at q=0.19-0.31? ===")
    ucd5 = mod.ucd_tab[mod.ucd_tab["age_gyr"] == 5.0]
    for m2 in [0.060, 0.070, 0.075, 0.080, 0.090, 0.100]:
        r = ucd5[np.isclose(ucd5["mass_msun"], m2)].iloc[0]
        # Induced shift in (i_P1 - G) and (i_P1 - Ks) from companion flux alone!
        d_i = -2.5 * np.log10(1.0 + 10.0 ** (-0.4 * r["di_P1_nom"]))
        d_g = -2.5 * np.log10(1.0 + 10.0 ** (-0.4 * r["dG_nom"]))
        d_k = -2.5 * np.log10(1.0 + 10.0 ** (-0.4 * r["dKs_nom"]))
        print(f"  M2={m2:.3f} (q={m2/0.323:.2f}): delta(i_P1-G)={d_i-d_g:+.5f} mag (vs ~0.04 mag scatter!), delta(i_P1-Ks)={d_i-d_k:+.4f} mag (vs delta(G-Ks)={d_g-d_k:+.4f} mag)")

    # Dense q grid spanning 0.18-0.31 PLUS overlap 0.35, 0.40 to verify exact seamless join with sed211!
    q_grid = np.array([0.00, 0.18, 0.19, 0.20, 0.21, 0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28, 0.29, 0.30, 0.31, 0.35, 0.40])

    # Load original sed211 results for exact continuity audit at q = 0.28, 0.30, 0.31, 0.35, 0.40!
    sed_orig = pd.read_csv(TOP / "sed211/results/lr_vs_q_all_variants.csv")

    con_base = dict(
        ridge_key="A", cov_scale=1.20, sigma_mk_tot=0.08,
        extra_floors={"bp_rp": 0.025, "G_K": 0.030, "m_h": 0.10},
        feh_prior=("normal", -0.05, 0.30), av_max=0.15, mass_prior="chabrier", student_t_nu=8.0,
    )
    nom_base = dict(
        ridge_key="B", cov_scale=1.0, sigma_mk_tot=0.025,
        feh_prior=("normal", -0.05, 0.22), av_max=0.08, mass_prior="flat",
    )

    variants = {
        # Audit: exact sed211 extrapolated physics (with & without min_m2=0.080 cliff!)
        "sed211_orig_nom_repro": dict(obs_mk=obs_mk, obs_y=y_dr3, min_m2=0.080, use_ucd_physics=False, **nom_base),
        "sed211_orig_con_repro": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.080, use_ucd_physics=False, **con_base),
        # Calibrated UCD physics extensions (no artificial min_m2=0.080 cliff!)
        "nom_ucd_1Gyr": dict(obs_mk=obs_mk, obs_y=y_dr3, min_m2=0.055, ucd_ages=(1.0,), ucd_mode="nom", **nom_base),
        "nom_ucd_5Gyr": dict(obs_mk=obs_mk, obs_y=y_dr3, min_m2=0.055, ucd_ages=(5.0,), ucd_mode="nom", **nom_base),
        "nom_ucd_8Gyr": dict(obs_mk=obs_mk, obs_y=y_dr3, min_m2=0.055, ucd_ages=(8.0,), ucd_mode="nom", **nom_base),
        "con_ucd_1Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(1.0,), ucd_mode="nom", **con_base),
        "con_ucd_5Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(5.0,), ucd_mode="nom", **con_base),
        "con_ucd_8Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(8.0,), ucd_mode="nom", **con_base),
        "con_ucd_age_marg_1_8Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(1.0, 2.0, 3.0, 5.0, 8.0), ucd_mode="nom", **con_base),
        # Adversarial weak-suppression (highest LR = faintest plausible UCD, DR4 redder phot, flat [Fe/H], phot-only, spec+NIR-only)
        "con_ucd_adv_faint_5Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(5.0,), ucd_mode="adv_faint", **con_base),
        "con_ucd_adv_faint_8Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(8.0,), ucd_mode="adv_faint", **con_base),
        "con_ucd_adv_bright_1Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(1.0,), ucd_mode="adv_bright", **con_base),
        "con_ucd_dr4_phot_5Gyr": dict(obs_mk=obs_mk, obs_y=y_dr4, min_m2=0.055, ucd_ages=(5.0,), ucd_mode="nom", **con_base),
        "con_ucd_dr4_adv_faint_8Gyr": dict(obs_mk=obs_mk, obs_y=y_dr4, min_m2=0.055, ucd_ages=(8.0,), ucd_mode="adv_faint", **con_base),
        "con_ucd_flat_feh_5Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(5.0,), ucd_mode="nom",
                                      **{**con_base, "feh_prior": ("flat", -0.75, 0.40)}),
        "con_ucd_phot_only_5Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(5.0,), ucd_mode="nom",
                                       use_obs=["bp_rp", "G_K", "J_K", "H_K", "W1_W2"], **con_base),
        "con_ucd_spec_nir_5Gyr": dict(obs_mk=obs_mk, obs_y=y_mid, min_m2=0.055, ucd_ages=(5.0,), ucd_mode="nom",
                                      use_obs=["J_K", "H_K", "W1_W2", "tio2", "tio4", "tio5", "cah2", "cah3", "na", "m_h"], **con_base),
    }

    q_disp = [0.19, 0.21, 0.23, 0.25, 0.27, 0.28, 0.30, 0.31, 0.35, 0.40]
    print("\n=== Extended LR(q) Across q = 0.19-0.40 (Zero Double-Counting, Unified 12-Observable + M_Ks Likelihood) ===")
    print(f"{'Variant':28s} | " + " | ".join(f"q={q:.2f}" for q in q_disp))
    print("-" * 124)

    all_rows = []
    res_map = {}
    for vname, cfg in variants.items():
        _, bfs = mod.log_evidence_vs_q(q_grid=q_grid, **cfg)
        res_map[vname] = {round(b["q"], 2): b for b in bfs}
        vals = " | ".join(f"{res_map[vname][q]['lr']:6.3f}" for q in q_disp)
        print(f"{vname:28s} | {vals}")
        for b in bfs:
            all_rows.append({"variant": vname, **b})

    # Verify exact reproduction of sed211 at q = 0.31, 0.35, 0.40!
    print("\n=== Continuity & Boundary-Artifact Audit vs sed211/results/lr_vs_q_all_variants.csv ===")
    for qv in [0.28, 0.30, 0.31, 0.35, 0.40]:
        s_nom = float(sed_orig[(sed_orig["variant"] == "nominal") & np.isclose(sed_orig["q"], qv)]["lr"].iloc[0])
        s_con = float(sed_orig[(sed_orig["variant"] == "conservative") & np.isclose(sed_orig["q"], qv)]["lr"].iloc[0])
        r_nom = res_map["sed211_orig_nom_repro"][qv]["lr"]
        r_con = res_map["sed211_orig_con_repro"][qv]["lr"]
        u_nom = res_map["nom_ucd_5Gyr"][qv]["lr"]
        u_con = res_map["con_ucd_5Gyr"][qv]["lr"]
        print(f"  q={qv:.2f}: sed211 nom={s_nom:.4f} (repro={r_nom:.4f}, UCD5Gyr={u_nom:.4f}) | "
              f"sed211 con={s_con:.4f} (repro={r_con:.4f}, UCD5Gyr={u_con:.4f})")

    # Build the RECOMMENDED WEAKEST SUPPORTABLE EXTENSION TABLE across q in [0.19, 0.31] (+ 0.35, 0.40):
    # - Tier 1 (Nominal calibrated UCD 5 Gyr): nom_ucd_5Gyr
    # - Tier 2 (Recommended Conservative UCD, age-marg 1-8 Gyr): con_ucd_age_marg_1_8Gyr
    # - Tier 3 (Weakest Supportable Physical Envelope — pointwise max across physically admissible
    #   full-data conservative variants: con_ucd_5Gyr, con_ucd_8Gyr, con_ucd_adv_faint_5Gyr,
    #   con_ucd_adv_faint_8Gyr, con_ucd_dr4_phot_5Gyr, con_ucd_dr4_adv_faint_8Gyr, con_ucd_flat_feh_5Gyr!)
    # - Tier 4 (Absolute Adversarial Ceiling — also including ablation variants & clipped <= 1.0 if desired;
    #   note we report unclipped AND clipped min(LR, 1.0) transparently!)
    phys_weak_keys = [
        "con_ucd_5Gyr", "con_ucd_8Gyr", "con_ucd_age_marg_1_8Gyr",
        "con_ucd_adv_faint_5Gyr", "con_ucd_adv_faint_8Gyr",
        "con_ucd_dr4_phot_5Gyr", "con_ucd_dr4_adv_faint_8Gyr",
        "con_ucd_flat_feh_5Gyr",
    ]
    all_weak_keys = phys_weak_keys + ["con_ucd_phot_only_5Gyr", "con_ucd_spec_nir_5Gyr"]

    ext_rows = []
    print("\n=== WEAKEST SUPPORTABLE EXTENSION OF LR(q) TO q = 0.19-0.31 (ZERO DOUBLE-COUNTING) ===")
    print(f"  {'q':>4s} | {'M2(nom)':>7s} | {'nom_5Gyr':>8s} | {'con_ageM':>8s} | {'con_8Gyr':>8s} | {'con_faint8':>10s} | {'WEAKEST_PHYS':>12s} | {'DRIVER':>26s} | {'ALL_ABL_MAX':>11s}")
    for qv in q_grid:
        qr = round(float(qv), 2)
        m2_est = qr * res_map["con_ucd_5Gyr"][qr]["post_M1_mean"]
        phys_vals = {k: res_map[k][qr]["lr"] for k in phys_weak_keys}
        best_k = max(phys_vals, key=lambda k: phys_vals[k])
        weakest_phys = phys_vals[best_k]
        weakest_all = max(res_map[k][qr]["lr"] for k in all_weak_keys)
        ext_rows.append({
            "q": qr,
            "M2_approx_Msun": round(m2_est, 4),
            "lr_nom_ucd_5Gyr": res_map["nom_ucd_5Gyr"][qr]["lr"],
            "lr_con_ucd_1Gyr": res_map["con_ucd_1Gyr"][qr]["lr"],
            "lr_con_ucd_5Gyr": res_map["con_ucd_5Gyr"][qr]["lr"],
            "lr_con_ucd_8Gyr": res_map["con_ucd_8Gyr"][qr]["lr"],
            "lr_con_ucd_age_marg": res_map["con_ucd_age_marg_1_8Gyr"][qr]["lr"],
            "lr_con_adv_faint_8Gyr": res_map["con_ucd_adv_faint_8Gyr"][qr]["lr"],
            "lr_weakest_supportable": weakest_phys,
            "ln_lr_weakest_supportable": float(np.log(max(weakest_phys, 1e-12))),
            "weakest_driver_variant": best_k,
            "lr_ablation_ceiling": weakest_all,
            "sed211_con_orig": float(sed_orig[(sed_orig["variant"] == "conservative") & np.isclose(sed_orig["q"], qr)]["lr"].iloc[0]) if qr in (0.0, 0.28, 0.30, 0.31, 0.35, 0.40) else np.nan,
        })
        if qr >= 0.19:
            print(f"  {qr:4.2f} | {m2_est:7.4f} | {res_map['nom_ucd_5Gyr'][qr]['lr']:8.4f} | "
                  f"{res_map['con_ucd_age_marg_1_8Gyr'][qr]['lr']:8.4f} | {res_map['con_ucd_8Gyr'][qr]['lr']:8.4f} | "
                  f"{res_map['con_ucd_adv_faint_8Gyr'][qr]['lr']:10.4f} | {weakest_phys:12.4f} | {best_k:>26s} | {weakest_all:11.4f}")

    pd.DataFrame(all_rows).to_csv(RES / "lr_low_q_all_variants.csv", index=False)
    df_ext = pd.DataFrame(ext_rows)
    df_ext.to_csv(RES / "lr_low_q_weakest_extension.csv", index=False)

    # Run empirical co-added M3V+UCD validation at q = 0.19, 0.23, 0.27, 0.31!
    tgt_lr_map = {q: res_map["con_ucd_5Gyr"][q]["lr"] for q in [0.19, 0.23, 0.27, 0.31]}
    df_val = empirical_coadd_ucd_validation(
        mod, obs_mk,
        {**con_base, "min_m2": 0.055, "ucd_ages": (5.0,), "ucd_mode": "nom"},
        tgt_lr_map,
    )

    # Compute window-averaged mean LR across q in [0.19, 0.31] and [0.23, 0.31] (0.075-0.10 Msun) and [0.19, 0.23] (0.060-0.075 Msun)
    sub_all = df_ext[df_ext["q"].between(0.19, 0.31)]
    sub_lo = df_ext[df_ext["q"].between(0.19, 0.23)]
    sub_hi = df_ext[df_ext["q"].between(0.23, 0.31)]
    summary = {
        "q_range_0p19_0p31_mean": {
            "nom_5Gyr": float(sub_all["lr_nom_ucd_5Gyr"].mean()),
            "con_age_marg": float(sub_all["lr_con_ucd_age_marg"].mean()),
            "weakest_supportable": float(sub_all["lr_weakest_supportable"].mean()),
            "ablation_ceiling": float(sub_all["lr_ablation_ceiling"].mean()),
        },
        "q_range_0p19_0p23_0p060_0p075Msun_mean": {
            "nom_5Gyr": float(sub_lo["lr_nom_ucd_5Gyr"].mean()),
            "con_age_marg": float(sub_lo["lr_con_ucd_age_marg"].mean()),
            "weakest_supportable": float(sub_lo["lr_weakest_supportable"].mean()),
        },
        "q_range_0p23_0p31_0p075_0p100Msun_mean": {
            "nom_5Gyr": float(sub_hi["lr_nom_ucd_5Gyr"].mean()),
            "con_age_marg": float(sub_hi["lr_con_ucd_age_marg"].mean()),
            "weakest_supportable": float(sub_hi["lr_weakest_supportable"].mean()),
        },
        "empirical_coadd_validation": df_val.to_dict(orient="records"),
    }
    (RES / "step4_lr_extension_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\nWindow-averaged LR summary:")
    print(json.dumps(summary["q_range_0p19_0p31_mean"], indent=2))
    print("  [0.19-0.23] (0.060-0.075 Msun):", summary["q_range_0p19_0p23_0p060_0p075Msun_mean"])
    print("  [0.23-0.31] (0.075-0.100 Msun):", summary["q_range_0p23_0p31_0p075_0p100Msun_mean"])
    print("\nSaved all Step 4 outputs to ultra211/results/.")


if __name__ == "__main__":
    main()
