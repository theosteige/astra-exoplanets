#!/usr/bin/env python3
"""Core paired unequal-template PHOENIX-ACES Gaia DR4 RVS spectral likelihood engine
for retrospective adversarial calibration on EPIC 211904757 (strictly inside ./rvsgrid211/).

Features:
  - Loads official Göttingen PHOENIX-ACES HiRes grid (2600-3600 K, logg 4.5-5.5, [Fe/H] -1.0..+0.5)
    with smooth shape/flux interpolation in (Teff, logg, [Fe/H]).
  - Physical stellar mass -> (Teff, R, logg, qL_RVS) mappings anchored to sed211, mamajek_mlr.txt,
    and ultra211 (plus explicit cooler-primary stress brackets).
  - Broadband continuum nuisance (per-epoch poly_deg = 1..4, optional unflattened TiO slope),
    rotational broadening (shared or differential vsini1, vsini2), variable Ca II / cool line ratios,
    and physical mid-M chromospheric Ca II IR triplet core-emission infill.
  - Exact full-covariance GLS Gram-matrix engine supporting UNEQUAL templates (T1, T2) and
    both global contrast alpha and independent two-component contrast (alpha1, alpha2).
  - Exact like-to-like decomposition:
      lnLR_total = lnLR_dyn (moving binary vs stationary identical composite)
                 + lnLR_static (stationary composite vs single-star null)
    isolating pure time-varying dynamical evidence from static spectral mismatch.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from numba import njit
from scipy.linalg import cholesky, solve_triangular
from scipy.ndimage import gaussian_filter1d
from scipy.special import logsumexp

ROOT = Path(__file__).resolve().parents[1]
RVSGRID_DIR = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT / "twin211"), str(ROOT / "astrom211"), str(ROOT / "src")]

import kepler_rvs as kr  # noqa: E402
import epic211_sb_physics as sb_phys  # noqa: E402

C_KMS = kr.C_KMS
CAII_VAC_NM = kr.CAII_VAC_NM
WL_MIN_FIT = kr.WL_MIN_FIT
WL_MAX_FIT = kr.WL_MAX_FIT


# =============================================================================
# 1. PHOENIX-ACES Grid Loader & Physical Template Builder
# =============================================================================

class PhoenixGrid:
    """In-memory interface to the cropped 835-880 nm PHOENIX-ACES HiRes grid."""

    def __init__(self, tpl_dir: Path | None = None):
        if tpl_dir is None:
            tpl_dir = RVSGRID_DIR / "templates"
        self.tpl_dir = tpl_dir
        self.npz = np.load(tpl_dir / "phoenix_rvsgrid_hires.npz")
        self.receipts = json.loads((tpl_dir / "grid_receipts.json").read_text())
        self.wl_hi = self.npz["wl_hires_nm"].astype(np.float64)
        self.in_rvs_hi = (self.wl_hi >= 846.0) & (self.wl_hi <= 870.0)

        self.catalog = pd.DataFrame(self.receipts["catalog"])
        # Index available (teff, logg, feh) -> (key, mean_flux_rvs, median_flux_rvs)
        self._lookup: dict[tuple[int, int, int], str] = {}
        self._flux_mean: dict[str, float] = {}
        self._flux_med: dict[str, float] = {}
        for _, row in self.catalog.iterrows():
            tk = (int(round(row["teff"])), int(round(row["logg"] * 10)), int(round(row["feh"] * 10)))
            k = str(row["key"])
            self._lookup[tk] = k
            self._flux_mean[k] = float(row["mean_flux_rvs"])
            self._flux_med[k] = float(row["median_flux_rvs"])

        self._raw_cache: dict[str, np.ndarray] = {}
        self._tpl_cache: dict[tuple, tuple[np.ndarray, np.ndarray, float]] = {}

    def _get_norm_hires_exact(self, teff: int, logg_10: int, feh_10: int) -> tuple[np.ndarray, float]:
        """Return (flux / median_rvs_flux, mean_rvs_flux) for an exact grid node."""
        k = self._lookup[(teff, logg_10, feh_10)]
        if k not in self._raw_cache:
            arr = self.npz[k].astype(np.float64)
            self._raw_cache[k] = arr / self._flux_med[k]
        return self._raw_cache[k], self._flux_mean[k]

    def _avail_teffs(self, logg_10: int, feh_10: int) -> np.ndarray:
        ts = sorted(t for (t, g, z) in self._lookup if g == logg_10 and z == feh_10)
        return np.array(ts, dtype=int)

    def _interp_teff_at(self, teff: float, logg_10: int, feh_10: int) -> tuple[np.ndarray, float]:
        ts = self._avail_teffs(logg_10, feh_10)
        if len(ts) == 0:
            raise KeyError(f"No templates for logg={logg_10/10}, feh={feh_10/10}")
        tc = float(np.clip(teff, ts[0], ts[-1]))
        idx = int(np.searchsorted(ts, tc))
        if idx == 0:
            return self._get_norm_hires_exact(int(ts[0]), logg_10, feh_10)
        if idx >= len(ts):
            return self._get_norm_hires_exact(int(ts[-1]), logg_10, feh_10)
        t0, t1 = int(ts[idx - 1]), int(ts[idx])
        if t0 == t1 or abs(tc - t1) < 1e-6:
            return self._get_norm_hires_exact(t1, logg_10, feh_10)
        if abs(tc - t0) < 1e-6:
            return self._get_norm_hires_exact(t0, logg_10, feh_10)
        w = (tc - t0) / (t1 - t0)
        f0, m0 = self._get_norm_hires_exact(t0, logg_10, feh_10)
        f1, m1 = self._get_norm_hires_exact(t1, logg_10, feh_10)
        f_interp = (1.0 - w) * f0 + w * f1
        m_interp = float(np.exp((1.0 - w) * np.log(m0) + w * np.log(m1)))
        return f_interp, m_interp

    def _interp_teff_logg_at(self, teff: float, logg: float, feh_10: int) -> tuple[np.ndarray, float]:
        # Available logg_10 at this feh_10 that cover teff (or closest)
        gs = sorted({g for (t, g, z) in self._lookup if z == feh_10})
        # Check which logg_10 actually span near teff
        valid_gs = []
        for g in gs:
            ts = self._avail_teffs(g, feh_10)
            if ts[0] <= teff <= ts[-1]:
                valid_gs.append(g)
        if not valid_gs:
            valid_gs = [50]  # fallback to logg=5.0
        g_target = float(np.clip(logg * 10.0, valid_gs[0], valid_gs[-1]))
        idx = int(np.searchsorted(valid_gs, g_target))
        if idx == 0:
            return self._interp_teff_at(teff, valid_gs[0], feh_10)
        if idx >= len(valid_gs):
            return self._interp_teff_at(teff, valid_gs[-1], feh_10)
        g0, g1 = valid_gs[idx - 1], valid_gs[idx]
        if g0 == g1 or abs(g_target - g1) < 1e-6:
            return self._interp_teff_at(teff, g1, feh_10)
        if abs(g_target - g0) < 1e-6:
            return self._interp_teff_at(teff, g0, feh_10)
        w = (g_target - g0) / (g1 - g0)
        f0, m0 = self._interp_teff_at(teff, g0, feh_10)
        f1, m1 = self._interp_teff_at(teff, g1, feh_10)
        return (1.0 - w) * f0 + w * f1, float(np.exp((1.0 - w) * np.log(m0) + w * np.log(m1)))

    def get_hires(self, teff: float, logg: float = 5.0, feh: float = -0.21) -> tuple[np.ndarray, float]:
        """Interpolate normalized HiRes PHOENIX flux and RVS mean surface flux in (Teff, logg, [Fe/H])."""
        zs = sorted({z for (t, g, z) in self._lookup})
        z_target = float(np.clip(feh * 10.0, zs[0], zs[-1]))
        idx = int(np.searchsorted(zs, z_target))
        if idx == 0:
            return self._interp_teff_logg_at(teff, logg, zs[0])
        if idx >= len(zs):
            return self._interp_teff_logg_at(teff, logg, zs[-1])
        z0, z1 = zs[idx - 1], zs[idx]
        if z0 == z1 or abs(z_target - z1) < 1e-6:
            return self._interp_teff_logg_at(teff, logg, z1)
        if abs(z_target - z0) < 1e-6:
            return self._interp_teff_logg_at(teff, logg, z0)
        w = (z_target - z0) / (z1 - z0)
        f0, m0 = self._interp_teff_logg_at(teff, logg, z0)
        f1, m1 = self._interp_teff_logg_at(teff, logg, z1)
        return (1.0 - w) * f0 + w * f1, float(np.exp((1.0 - w) * np.log(m0) + w * np.log(m1)))

    def build_rvs_template(
        self,
        teff: float,
        logg: float = 5.0,
        feh: float = -0.21,
        R_eff: float = 11500.0,
        vsini_kms: float = 0.0,
        pixel_bin_nm: float = 0.025,
        flatten: bool = True,
        caii_scale: float = 1.0,
        cool_scale: float = 1.0,
        caii_infill: float = 0.0,
        caii_infill_fwhm_kms: float = 25.0,
    ) -> tuple[np.ndarray, np.ndarray, float]:
        """Construct RVS-convolved template on 0.5 km/s log-lambda grid (838-878 nm).

        Returns (wl_grid_nm, flux_norm, mean_surface_flux_rvs).
        - caii_infill in [0, 1]: physical chromospheric Gaussian emission fill-in of the
          three Ca II IR triplet line cores (850.036, 854.444, 866.452 nm vacuum) applied
          at high resolution BEFORE rotational and Gaia RVS LSF convolution.
        - caii_scale, cool_scale: independent line-ratio scaling of Ca II vs non-Ca II features.
        - flatten: if True, removes linear continuum slope on 846-870 nm (matching rvs211/twin211);
          if False, preserves true PHOENIX TiO/broadband continuum tilt across RVS.
        """
        cache_key = (
            round(float(teff), 1),
            round(float(logg), 2),
            round(float(feh), 3),
            round(float(R_eff), 1),
            round(float(vsini_kms), 2),
            round(float(pixel_bin_nm), 4),
            bool(flatten),
            round(float(caii_scale), 3),
            round(float(cool_scale), 3),
            round(float(caii_infill), 3),
            round(float(caii_infill_fwhm_kms), 1),
        )
        if cache_key in self._tpl_cache:
            return self._tpl_cache[cache_key]

        fl_hi, mean_fl_rvs = self.get_hires(teff, logg, feh)

        dv = 0.5
        wg = np.exp(np.arange(np.log(838.0), np.log(878.0), dv / C_KMS))
        fg = np.interp(wg, self.wl_hi, fl_hi)

        in_r = (wg >= 846.0) & (wg <= 870.0)
        fg = fg / np.median(fg[in_r])
        if flatten:
            coef = np.polyfit(wg[in_r] - 858.0, fg[in_r], 1)
            fg = fg / np.polyval(coef, wg - 858.0)

        # Physical mid-M chromospheric Ca II IR triplet core emission infill
        if caii_infill > 0.0:
            sig_em = caii_infill_fwhm_kms / (2.0 * np.sqrt(2.0 * np.log(2.0)))
            # Smooth slightly (~5 km/s) just to measure robust photospheric core depth
            fg_sm = gaussian_filter1d(fg, 5.0 / dv, mode="nearest")
            em = np.zeros_like(fg)
            for lam0 in CAII_VAC_NM:
                dv_line = C_KMS * (wg - lam0) / lam0
                local = np.abs(dv_line) <= 15.0
                # Core absorption depth below local pseudo-continuum (wings at +/- 0.5-0.8 nm)
                wing = (np.abs(wg - lam0) >= 0.45) & (np.abs(wg - lam0) <= 0.85)
                cont_loc = float(np.percentile(fg_sm[wing], 85)) if np.any(wing) else 1.0
                core_depth = max(0.0, cont_loc - float(np.min(fg_sm[local])))
                em += caii_infill * core_depth * np.exp(-0.5 * (dv_line / sig_em) ** 2)
            fg = fg + em

        # Variable Ca II vs cool neutral/TiO line-ratio scaling
        if caii_scale != 1.0 or cool_scale != 1.0:
            is_caii = (
                (np.abs(wg - CAII_VAC_NM[0]) <= 0.6)
                | (np.abs(wg - CAII_VAC_NM[1]) <= 0.6)
                | (np.abs(wg - CAII_VAC_NM[2]) <= 0.6)
            )
            sc_arr = np.where(is_caii, caii_scale, cool_scale)
            fg = 1.0 + sc_arr * (fg - 1.0)

        # 1. Rotational broadening (Gray 2005)
        if vsini_kms > 0.5:
            fg = np.convolve(fg, kr.rotation_kernel(vsini_kms, dv, eps=0.6), mode="same")

        # 2. Gaussian Gaia RVS instrumental LSF
        sig_kms = (C_KMS / R_eff) / (2.0 * np.sqrt(2.0 * np.log(2.0)))
        fc = gaussian_filter1d(fg, sig_kms / dv, mode="nearest")

        # 3. Exact 0.025 nm pixel-bin boxcar integration
        if pixel_bin_nm > 0.0:
            pix_kms = C_KMS * (pixel_bin_nm / 858.0)
            half_w = 0.5 * pix_kms / dv
            idx = np.arange(-int(np.ceil(half_w)), int(np.ceil(half_w)) + 1)
            overlap = np.clip(np.minimum(idx + 0.5, half_w) - np.maximum(idx - 0.5, -half_w), 0.0, 1.0)
            overlap /= np.sum(overlap)
            fc = np.convolve(fc, overlap, mode="same")

        fc = fc / np.median(fc[in_r])
        if flatten:
            coef2 = np.polyfit(wg[in_r] - 858.0, fc[in_r], 1)
            fc = fc / np.polyval(coef2, wg - 858.0)

        res = (wg, fc, mean_fl_rvs)
        if len(self._tpl_cache) < 512:
            self._tpl_cache[cache_key] = res
        return res


# =============================================================================
# 2. Empirical Stellar Mass -> (Teff, R, logg, qL_RVS) Relations
# =============================================================================

class StellarRelations:
    """Unified static stellar relations strictly from local astrom211, sed211, ultra211."""

    def __init__(self):
        # 1. Parse Mamajek (2022) dwarf sequence
        rows = []
        for line in (ROOT / "astrom211/data/mamajek_mlr.txt").read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            toks = line.split()
            if len(toks) >= 31 and toks[0].startswith(("K", "M", "L")):
                try:
                    rows.append((
                        toks[0], float(toks[1]), float(toks[6]),
                        float(toks[13]), float(toks[12]), float(toks[30]),
                    ))
                except ValueError:
                    pass
        mam = pd.DataFrame(rows, columns=["SpT", "Teff", "R", "M_G", "G_Rp", "M"]).sort_values("M")
        mam["M_Rp"] = mam["M_G"] - mam["G_Rp"]
        self.mam = mam

        # 2. Load sed211 lr_vs_q.csv & empirical_model.npz
        self.sed_q = pd.read_csv(ROOT / "sed211/results/lr_vs_q.csv")
        emp = np.load(ROOT / "sed211/results/empirical_model.npz", allow_pickle=True)
        self.mk_grid = emp["mk_grid"].astype(np.float64)
        self.ridgeB_teff = emp["ridgeB_teff"].astype(np.float64)
        self.c1_teff = float(emp["c1_teff"][0])  # dTeff / d[Fe/H] ~ -588 K/dex
        self.feh_pop = float(emp["feh_med_pop"][0])

        # Mann+19 coefficients matching sed211/04_binary_forward_model.py
        self.mann19_a = np.array([-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4])
        self.mann19_f = -0.0035

        # 3. Load ultra211 calibrated 5 Gyr UCD contrasts (0.060-0.120 Msun at [Fe/H]=-0.21)
        ucd = pd.read_csv(ROOT / "ultra211/results/ucd_contrasts_mass_age.csv")
        self.ucd5 = ucd[np.isclose(ucd["age_gyr"], 5.0)].sort_values("mass_msun")

    def mk_from_mass(self, mass: np.ndarray | float, feh: np.ndarray | float = -0.21) -> np.ndarray:
        mk_g = np.linspace(4.5, 10.8, 1261)
        x = mk_g - 7.5
        logm0 = np.polynomial.polynomial.polyval(x, self.mann19_a)
        m_arr = np.asarray(mass, dtype=np.float64)
        f_arr = np.asarray(feh, dtype=np.float64)
        # Broadcast
        m_b, f_b = np.broadcast_arrays(m_arr, f_arr)
        out = np.empty_like(m_b, dtype=np.float64)
        for idx in np.ndindex(m_b.shape):
            m_g = 10.0 ** (logm0 * (1.0 + self.mann19_f * f_b[idx]))
            out[idx] = np.interp(m_b[idx], m_g[::-1], mk_g[::-1])
        return out

    def radius_rsun(self, mass: np.ndarray | float) -> np.ndarray:
        m = np.asarray(mass, dtype=np.float64)
        # Smooth Mamajek M-R anchored to EPIC 211904757 (0.3233 -> 0.3406 Rsun)
        r_mam = np.interp(m, self.mam["M"].to_numpy(), self.mam["R"].to_numpy())
        # Anchor scale factor at 0.3233 Msun (~0.998, negligible)
        r_ref = float(np.interp(0.323295, self.mam["M"].to_numpy(), self.mam["R"].to_numpy()))
        return r_mam * (0.34056 / r_ref)

    def logg(self, mass: np.ndarray | float) -> np.ndarray:
        m = np.asarray(mass, dtype=np.float64)
        r = self.radius_rsun(m)
        g_cgs = (kr.G_SI * m * kr.MSUN_KG / (r * kr.RSUN_M) ** 2) * 100.0
        return np.log10(g_cgs)

    def teff_mamajek(self, mass: np.ndarray | float) -> np.ndarray:
        """Solar-metallicity Mamajek (2022) Teff(M) — naturally spans 3355 K (0.323) -> 3216 K (0.234) -> 2796 K (0.100)."""
        return np.interp(np.asarray(mass, dtype=np.float64), self.mam["M"].to_numpy(), self.mam["Teff"].to_numpy())

    def teff_sed_cal(self, mass: np.ndarray | float, feh: np.ndarray | float = -0.21) -> np.ndarray:
        """Metallicty-calibrated Mann+15 / sed211 Teff(M, [Fe/H]) smoothly stitched to ultra211 below 0.12 Msun."""
        m_arr, f_arr = np.broadcast_arrays(np.asarray(mass, dtype=np.float64), np.asarray(feh, dtype=np.float64))
        t_mam = self.teff_mamajek(m_arr)
        # Empirical metallicity shift at fixed mass: ~ -260 K/dex for mid-M (smaller than at fixed M_K
        # because M_K also shifts slightly; anchored to EPIC 211904757: 0.323 Msun @ -0.21 -> 3480 K,
        # 0.227 Msun @ -0.41 -> 3311 K from sed211/twin211, and ultra211 0.100 Msun @ -0.21 -> 2860 K!)
        # Verify at anchors:
        #   m=0.3233, Z=-0.21: t_mam=3355 + 125 = 3480 K (matches sed211 3480 +/- 75 K!)
        #   m=0.227,  Z=-0.41: t_mam=3204 + 107 = 3311 K (matches twin211 3311 +/- 56 K!)
        #   m=0.100,  Z=-0.21: t_mam=2796 +  64 = 2860 K (matches ultra211 2860 K!)
        # Smooth physical Z-shift scaling down below 0.20 Msun where ultra211 shows +32..+50 K at -0.21:
        z_coeff = np.interp(m_arr, [0.08, 0.10, 0.227, 0.323], [-180.0, -305.0, -261.0, -595.0])
        # Wait: at fixed M, check sed211's actual ridge + slope!
        # Let's anchor directly to sed211's empirical M_K -> Teff(M_K, [Fe/H]) where M_K <= 9.0,
        # blended cleanly into ultra211 below M = 0.12 Msun!
        mk = self.mk_from_mass(m_arr, f_arr)
        t_sed_raw = np.interp(mk, self.mk_grid, self.ridgeB_teff) + self.c1_teff * (f_arr - self.feh_pop)
        # Note: LAMOST raw Teff has +15 K offset vs Mann+15 Birky+20 scale (sed211 step2)
        t_sed = t_sed_raw - 15.0
        # For low masses (M < 0.14 Msun, M_K > 8.75), blend smoothly into ultra211 + Mamajek
        t_ucd = np.interp(m_arr, self.ucd5["mass_msun"].to_numpy(), self.ucd5["Teff2_K"].to_numpy())
        # Add mild Z adjustment relative to ultra211's -0.21
        t_ucd = t_ucd - 180.0 * (f_arr - (-0.21))
        w_low = np.clip((0.15 - m_arr) / (0.15 - 0.10), 0.0, 1.0)
        w_low = w_low * w_low * (3.0 - 2.0 * w_low)  # smooth Hermite
        t_out = (1.0 - w_low) * t_sed + w_low * t_ucd
        return np.clip(t_out, 2600.0, 3600.0)

    def qL_empirical_rp(self, m1: np.ndarray | float, m2: np.ndarray | float) -> np.ndarray:
        """Empirical Gaia RP-band flux ratio F2/F1 from Mamajek (closest broadband proxy to RVS 846-870 nm)."""
        mr1 = np.interp(np.asarray(m1, dtype=np.float64), self.mam["M"].to_numpy(), self.mam["M_Rp"].to_numpy())
        mr2 = np.interp(np.asarray(m2, dtype=np.float64), self.mam["M"].to_numpy(), self.mam["M_Rp"].to_numpy())
        return 10.0 ** (-0.4 * (mr2 - mr1))

    def qL_phoenix_rvs(
        self,
        grid: PhoenixGrid,
        m1: float,
        m2: float,
        t1: float,
        t2: float,
        lg1: float,
        lg2: float,
        feh: float,
    ) -> float:
        """Physical Gaia RVS (846-870 nm) flux ratio (R2/R1)^2 * <F_RVS,2> / <F_RVS,1> from PHOENIX-ACES."""
        r1 = float(self.radius_rsun(m1))
        r2 = float(self.radius_rsun(m2))
        _, fl1 = grid.get_hires(t1, lg1, feh)
        _, fl2 = grid.get_hires(t2, lg2, feh)
        return float(((r2 / r1) ** 2) * (fl2 / fl1))

    def scenario_component_params(
        self,
        q: float,
        grid: PhoenixGrid,
        mode: str = "paired_base",
        feh_override: float | None = None,
        flux_mode: str = "phoenix_rvs",
    ) -> dict:
        """Map mass ratio q to physical component parameters (M1, M2, T1, T2, logg1, logg2, feh, qL_RVS).

        Modes:
          - 'paired_base': M1=0.3233 Msun, M2=q*M1, [Fe/H]=-0.21, calibrated sed211 Teff(M,Z)
          - 'paired_blend': Flux-conserving M1=split_con(q), M2=q*M1, [Fe/H]=sed211_Z_con(q), sed211 Teff(M,Z)
          - 'paired_blend_mam': Flux-conserving M1=split_con(q), cooler Mamajek solar Teff scale (3340->3216 K)
          - 'paired_cool3200': Extreme cooler-primary bracket (T1 ~ 3200-3300 K, T2 ~ 2650-3200 K)
        """
        if mode == "paired_base":
            m1 = 0.323295
            feh = -0.21 if feh_override is None else feh_override
            m2 = q * m1
            t1 = float(self.teff_sed_cal(m1, feh))
            t2 = float(self.teff_sed_cal(m2, feh))
        elif mode == "paired_blend":
            m1 = float(np.interp(q, self.sed_q["q"], self.sed_q["post_M1_mean_conservative"]))
            feh = float(np.interp(q, self.sed_q["q"], self.sed_q["post_Z_mean_conservative"])) if feh_override is None else feh_override
            m2 = q * m1
            t1 = float(self.teff_sed_cal(m1, feh))
            t2 = float(self.teff_sed_cal(m2, feh))
        elif mode == "paired_blend_mam":
            m1 = float(np.interp(q, self.sed_q["q"], self.sed_q["post_M1_mean_conservative"]))
            feh = float(np.interp(q, self.sed_q["q"], self.sed_q["post_Z_mean_conservative"])) if feh_override is None else feh_override
            m2 = q * m1
            t1 = float(self.teff_mamajek(m1))
            t2 = float(self.teff_mamajek(m2))
        elif mode == "paired_cool3200":
            m1 = float(np.interp(q, self.sed_q["q"], self.sed_q["post_M1_mean_conservative"]))
            feh = -0.35 if feh_override is None else feh_override
            m2 = q * m1
            # Cooler primary scenario spanning 3300 K (low q) -> 3200 K (q=1) with T2=T1 at q=1
            dt_shift = float(self.teff_mamajek(0.234001) - 3200.0)
            t1 = float(np.clip(self.teff_mamajek(m1) - dt_shift, 3180.0, 3330.0))
            t2 = float(np.clip(self.teff_mamajek(m2) - dt_shift, 2600.0, t1))
        else:
            raise ValueError(f"Unknown mode: {mode}")

        lg1 = float(np.clip(self.logg(m1), 4.5, 5.5))
        lg2 = float(np.clip(self.logg(m2), 4.5, 5.5))
        qL_phx = self.qL_phoenix_rvs(grid, m1, m2, t1, t2, lg1, lg2, feh)
        qL_rp = float(self.qL_empirical_rp(m1, m2))

        if flux_mode == "phoenix_rvs":
            qL = qL_phx
        elif flux_mode == "emp_rp":
            qL = qL_rp
        elif flux_mode == "dark":
            qL = 0.0
        elif flux_mode == "bright2x":
            qL = min(1.0, 2.0 * qL_phx)
        else:
            raise ValueError(f"Unknown flux_mode: {flux_mode}")

        return {
            "q": float(q),
            "m1": m1,
            "m2": m2,
            "t1": t1,
            "t2": t2,
            "logg1": lg1,
            "logg2": lg2,
            "feh": feh,
            "qL": float(min(1.0, qL)),
            "qL_phoenix_rvs": float(min(1.0, qL_phx)),
            "qL_emp_rp": float(min(1.0, qL_rp)),
        }


# =============================================================================
# 3. Fast Numba Evaluators for Unequal-Template Gram GLS
# =============================================================================

@njit(cache=False)
def fast_profiles_unequal(
    v1: np.ndarray,
    v2: np.ndarray,
    ratio: np.ndarray,
    grid: np.ndarray,
    b1: np.ndarray,
    g11: np.ndarray,
    b2: np.ndarray,
    g22: np.ndarray,
    G12: np.ndarray,
    vmin: float,
    dv: float,
    a_lo: float = 0.65,
    a_hi: float = 1.35,
) -> np.ndarray:
    """Exact unequal-template Gram-GLS log-likelihood profile over systemic gamma.

    Returns array (N_orbits, N_gamma) of 0.5 * (y^T y - chi2_freeA).
    """
    n_orb = len(v1)
    n_g = len(grid)
    n_ep = v1.shape[1]
    nv_max = b1.shape[1] - 2
    out = np.empty((n_orb, n_g), dtype=np.float64)
    for i in range(n_orb):
        p1 = 1.0 / (1.0 + ratio[i])
        p2 = 1.0 - p1
        p1_2 = p1 * p1
        p2_2 = p2 * p2
        p12 = 2.0 * p1 * p2
        for j in range(n_g):
            b = 0.0
            norm = 0.0
            gamma = grid[j]
            for k in range(n_ep):
                x = (v1[i, k] + gamma - vmin) / dv
                y = (v2[i, k] + gamma - vmin) / dv
                if x < 0.0:
                    x = 0.0
                elif x > nv_max:
                    x = nv_max + 0.999999
                if y < 0.0:
                    y = 0.0
                elif y > nv_max:
                    y = nv_max + 0.999999
                ix = int(x)
                iy = int(y)
                fx = x - ix
                fy = y - iy
                u = 1.0 - fx
                v = 1.0 - fy
                a1 = b1[k, ix] * u + b1[k, ix + 1] * fx
                d1 = g11[k, ix] * u + g11[k, ix + 1] * fx
                if p2 > 0.0:
                    a2 = b2[k, iy] * v + b2[k, iy + 1] * fy
                    d2 = g22[k, iy] * v + g22[k, iy + 1] * fy
                    c12 = (
                        u * (G12[k, ix, iy] * v + G12[k, ix, iy + 1] * fy)
                        + fx * (G12[k, ix + 1, iy] * v + G12[k, ix + 1, iy + 1] * fy)
                    )
                    b += a1 * p1 + a2 * p2
                    norm += p1_2 * d1 + p2_2 * d2 + p12 * c12
                else:
                    b += a1
                    norm += d1
            depth = b / (norm if norm > 1e-12 else 1e-12)
            if depth < a_lo:
                depth = a_lo
            elif depth > a_hi:
                depth = a_hi
            out[i, j] = depth * b - 0.5 * depth * depth * norm
    return out


@njit(cache=False)
def fast_profiles_unequal_alpha2(
    v1: np.ndarray,
    v2: np.ndarray,
    ratio: np.ndarray,
    grid: np.ndarray,
    b1: np.ndarray,
    g11: np.ndarray,
    b2: np.ndarray,
    g22: np.ndarray,
    G12: np.ndarray,
    vmin: float,
    dv: float,
    a1_lo: float = 0.65,
    a1_hi: float = 1.35,
    a2_lo: float = 0.30,
    a2_hi: float = 1.70,
) -> np.ndarray:
    """Exact unequal-template Gram-GLS with INDEPENDENT component line-depth scaling
    (alpha1 in [a1_lo, a1_hi], alpha2 in [a2_lo, a2_hi]), solving the exact 2x2
    box-constrained quadratic maximization at every (orbit, gamma).
    """
    n_orb = len(v1)
    n_g = len(grid)
    n_ep = v1.shape[1]
    nv_max = b1.shape[1] - 2
    out = np.empty((n_orb, n_g), dtype=np.float64)

    for i in range(n_orb):
        p1 = 1.0 / (1.0 + ratio[i])
        p2 = 1.0 - p1
        p1_2 = p1 * p1
        p2_2 = p2 * p2
        p1p2 = p1 * p2
        for j in range(n_g):
            B1 = 0.0
            B2 = 0.0
            H11 = 0.0
            H22 = 0.0
            H12 = 0.0
            gamma = grid[j]
            for k in range(n_ep):
                x = (v1[i, k] + gamma - vmin) / dv
                y = (v2[i, k] + gamma - vmin) / dv
                if x < 0.0:
                    x = 0.0
                elif x > nv_max:
                    x = nv_max + 0.999999
                if y < 0.0:
                    y = 0.0
                elif y > nv_max:
                    y = nv_max + 0.999999
                ix = int(x)
                iy = int(y)
                fx = x - ix
                fy = y - iy
                u = 1.0 - fx
                v = 1.0 - fy
                B1 += (b1[k, ix] * u + b1[k, ix + 1] * fx) * p1
                H11 += (g11[k, ix] * u + g11[k, ix + 1] * fx) * p1_2
                if p2 > 0.0:
                    B2 += (b2[k, iy] * v + b2[k, iy + 1] * fy) * p2
                    H22 += (g22[k, iy] * v + g22[k, iy + 1] * fy) * p2_2
                    c12 = (
                        u * (G12[k, ix, iy] * v + G12[k, ix, iy + 1] * fy)
                        + fx * (G12[k, ix + 1, iy] * v + G12[k, ix + 1, iy + 1] * fy)
                    )
                    H12 += c12 * p1p2

            if p2 <= 0.0 or H22 <= 1e-12:
                a1 = B1 / (H11 if H11 > 1e-12 else 1e-12)
                if a1 < a1_lo:
                    a1 = a1_lo
                elif a1 > a1_hi:
                    a1 = a1_hi
                out[i, j] = a1 * B1 - 0.5 * a1 * a1 * H11
                continue

            # Exact 2D box-constrained maximum of Q(a1,a2) = a1*B1 + a2*B2 - 0.5*(a1^2 H11 + 2 a1 a2 H12 + a2^2 H22)
            best = -1e300
            # 1. Unconstrained interior
            det = H11 * H22 - H12 * H12
            if det > 1e-12:
                a1 = (H22 * B1 - H12 * B2) / det
                a2 = (H11 * B2 - H12 * B1) / det
                if a1_lo <= a1 <= a1_hi and a2_lo <= a2 <= a2_hi:
                    val = a1 * B1 + a2 * B2 - 0.5 * (a1 * a1 * H11 + 2.0 * a1 * a2 * H12 + a2 * a2 * H22)
                    if val > best:
                        best = val
            # 2. Edges at fixed a1 in {a1_lo, a1_hi}
            for e1 in range(2):
                a1 = a1_lo if e1 == 0 else a1_hi
                a2 = (B2 - a1 * H12) / (H22 if H22 > 1e-12 else 1e-12)
                if a2 < a2_lo:
                    a2 = a2_lo
                elif a2 > a2_hi:
                    a2 = a2_hi
                val = a1 * B1 + a2 * B2 - 0.5 * (a1 * a1 * H11 + 2.0 * a1 * a2 * H12 + a2 * a2 * H22)
                if val > best:
                    best = val
            # 3. Edges at fixed a2 in {a2_lo, a2_hi}
            for e2 in range(2):
                a2 = a2_lo if e2 == 0 else a2_hi
                a1 = (B1 - a2 * H12) / (H11 if H11 > 1e-12 else 1e-12)
                if a1 < a1_lo:
                    a1 = a1_lo
                elif a1 > a1_hi:
                    a1 = a1_hi
                val = a1 * B1 + a2 * B2 - 0.5 * (a1 * a1 * H11 + 2.0 * a1 * a2 * H12 + a2 * a2 * H22)
                if val > best:
                    best = val
            out[i, j] = best
    return out


def stationary_composite_profile(
    ratio_vec: np.ndarray,
    grid: np.ndarray,
    b1: np.ndarray,
    g11: np.ndarray,
    b2: np.ndarray,
    g22: np.ndarray,
    G12: np.ndarray,
    vmin: float,
    dv: float,
    a_lo: float = 0.65,
    a_hi: float = 1.35,
    alpha2_bounds: tuple[float, float] | None = None,
) -> np.ndarray:
    """Evaluate stationary (co-moving v1=v2=gamma) composite profile for each draw's flux ratio.

    Returns (N_orbits, N_gamma) of 0.5 * (y^T y - chi2_stat_comp), matching fast_profiles_unequal.
    """
    n_ep = b1.shape[0]
    zeros = np.zeros((len(ratio_vec), n_ep), dtype=np.float64)
    if alpha2_bounds is None:
        return fast_profiles_unequal(zeros, zeros, ratio_vec, grid, b1, g11, b2, g22, G12, vmin, dv, a_lo, a_hi)
    return fast_profiles_unequal_alpha2(
        zeros, zeros, ratio_vec, grid, b1, g11, b2, g22, G12, vmin, dv, a_lo, a_hi, alpha2_bounds[0], alpha2_bounds[1]
    )


def build_gram_unequal(
    wh: dict,
    tw1: np.ndarray,
    tf1: np.ndarray,
    tw2: np.ndarray | None,
    tf2: np.ndarray | None,
    v_min: float,
    v_max: float,
    dv: float = 1.0,
    ep_idx: np.ndarray | None = None,
) -> dict:
    """Memory-efficient unequal-template Gram builder (computes one epoch at a time,
    peak RAM < 300 MB for nv <= 1140). Optionally restricts to a subset of epochs ep_idx.
    """
    v_grid = np.arange(v_min, v_max + 0.25 * dv, dv, dtype=np.float64)
    nv = len(v_grid)
    if ep_idx is None:
        ep_idx = np.arange(len(wh["w_list"]), dtype=np.intp)
    else:
        ep_idx = np.asarray(ep_idx, dtype=np.intp)
    n_ep = len(ep_idx)
    same = (tw2 is None) or (tf2 is None)

    b1 = np.empty((n_ep, nv), dtype=np.float64)
    g11 = np.empty((n_ep, nv), dtype=np.float64)
    G12 = np.empty((n_ep, nv, nv), dtype=np.float64)
    if not same:
        b2 = np.empty((n_ep, nv), dtype=np.float64)
        g22 = np.empty((n_ep, nv), dtype=np.float64)
    else:
        b2 = b1
        g22 = g11

    cov_mode = wh["cov_mode"]
    for out_k, i in enumerate(ep_idx):
        w_i = wh["w_list"][i]
        L_i = wh["chols"][i]
        Q_i = wh["Qs"][i]
        yp_i = wh["yp_list"][i]

        ws = w_i[None, :] / (1.0 + v_grid[:, None] / C_KMS)
        D1 = np.interp(ws, tw1, tf1) - 1.0
        if cov_mode == "diag":
            Dw1 = D1 / L_i[0, 0]
        else:
            Dw1 = solve_triangular(L_i, D1.T, lower=True).T
        Dp1 = Dw1 - (Dw1 @ Q_i) @ Q_i.T
        b1[out_k] = Dp1 @ yp_i
        g11[out_k] = np.einsum("ij,ij->i", Dp1, Dp1)

        if not same:
            D2 = np.interp(ws, tw2, tf2) - 1.0
            if cov_mode == "diag":
                Dw2 = D2 / L_i[0, 0]
            else:
                Dw2 = solve_triangular(L_i, D2.T, lower=True).T
            Dp2 = Dw2 - (Dw2 @ Q_i) @ Q_i.T
            b2[out_k] = Dp2 @ yp_i
            g22[out_k] = np.einsum("ij,ij->i", Dp2, Dp2)
            G12[out_k] = Dp1 @ Dp2.T
        else:
            G12[out_k] = Dp1 @ Dp1.T

    return {
        "v_grid": v_grid,
        "v_min": float(v_grid[0]),
        "dv": float(dv),
        "b1": b1,
        "g11": g11,
        "b2": b2,
        "g22": g22,
        "G12": G12,
        "yy_sum": float(np.sum(wh["yy_arr"][ep_idx])),
        "ep_idx": ep_idx,
    }


def eval_single_star_profile(
    wh: dict,
    tw: np.ndarray,
    tf: np.ndarray,
    g_grid: np.ndarray,
    a_lo: float = 0.65,
    a_hi: float = 1.35,
    ep_idx: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact single-star GLS profile on g_grid (no velocity grid interpolation needed!).

    Returns (half_dchi2_freeA(g_grid), alpha_hat(g_grid)) where half_dchi2 = 0.5*(y^T y - chi2).
    """
    if ep_idx is None:
        ep_idx = np.arange(len(wh["w_list"]), dtype=np.intp)
    else:
        ep_idx = np.asarray(ep_idx, dtype=np.intp)
    cov_mode = wh["cov_mode"]
    b_tot = np.zeros(len(g_grid), dtype=np.float64)
    g_tot = np.zeros(len(g_grid), dtype=np.float64)
    for i in ep_idx:
        w_i = wh["w_list"][i]
        L_i = wh["chols"][i]
        Q_i = wh["Qs"][i]
        yp_i = wh["yp_list"][i]
        ws = w_i[None, :] / (1.0 + g_grid[:, None] / C_KMS)
        D = np.interp(ws, tw, tf) - 1.0
        if cov_mode == "diag":
            Dw = D / L_i[0, 0]
        else:
            Dw = solve_triangular(L_i, D.T, lower=True).T
        Dp = Dw - (Dw @ Q_i) @ Q_i.T
        b_tot += Dp @ yp_i
        g_tot += np.einsum("ij,ij->i", Dp, Dp)
    alpha = np.clip(b_tot / np.maximum(g_tot, 1e-12), a_lo, a_hi)
    half_dchi2 = alpha * b_tot - 0.5 * (alpha ** 2) * g_tot
    return half_dchi2, alpha


# =============================================================================
# 4. Reduction Ratio-of-Integrals & Seed-Jackknife Uncertainty Helper
# =============================================================================

def odds_jackknife(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float, float]:
    """Exact leave-one-seed-out ratio-of-integrals matching src/epic211_sb_report.py:odds."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    assert len(x) == len(y) and len(x) > 1
    lo = x.max()
    hi = y.max()
    a = np.exp(x - lo)
    b = np.exp(y - hi)
    v = np.exp(lo - hi) * (a.sum() - a) / (b.sum() - b)
    ratio = float(np.exp(lo - hi) * a.sum() / b.sum())
    se = float((len(v) - 1) ** 0.5 * v.std())
    return ratio, se, float(v.min()), float(v.max())


def load_alternating_refs() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Load exact per-seed reference lnZ arrays (tp, singleall) for all 17 K2 reductions."""
    alt_dir = ROOT / "astra-exoplanets/habitable-zone/reports/epic211904757/validation/alternating"
    z = pd.concat(
        [pd.read_csv(p).assign(group=p.name.split("_")[0]) for p in sorted(alt_dir.glob("*_16_5728.csv"))],
        ignore_index=True,
    )
    refs = {}
    for case, t in z.groupby("case", sort=False):
        tp = "tpflat" if "flat" in case else "tp"
        y_tp = t[t.model == tp].sort_values("seed").lnZ.to_numpy()
        y_sa = t[t.model == "singleall"].sort_values("seed").lnZ.to_numpy()
        refs[case] = (y_tp, y_sa)
    return refs


def summarize_conditional_lr(
    df_post: pd.DataFrame,
    lnlr_vec: np.ndarray,
    refs: dict[str, tuple[np.ndarray, np.ndarray]],
    cases: list[str] | None = None,
    subset_mask: np.ndarray | None = None,
) -> pd.DataFrame:
    """Compute exact conditional spectral LR = Z(phot + spec) / Z(phot) across reductions,
    with seed-jackknife SE, LOO min/max, ESS, largest weight, and posterior mean q, e.
    """
    if cases is None:
        cases = list(refs.keys())
    n_log = 16.0 * np.log(2.0)
    seeds = list(range(5728, 5736))
    rows = []
    for case in cases:
        tp, phot = refs[case]
        x = df_post["lw_" + case].to_numpy(dtype=np.float64)
        good = np.isfinite(x)
        if subset_mask is not None:
            good = good & subset_mask
        a = df_post.loc[good]
        xg = x[good]
        add = lnlr_vec[good]
        ids = a["seed"].to_numpy()
        ix = [ids == s for s in seeds]
        # Photometric denominator on the exact same draws (plus captured fraction vs full phot)
        pre = np.array([logsumexp(xg[m]) - n_log if np.any(m) else -np.inf for m in ix])
        captured = float(np.exp(logsumexp(pre + n_log) - logsumexp(phot + n_log)))
        xx = xg + add
        y = np.array([logsumexp(xx[m]) - n_log if np.any(m) else -np.inf for m in ix])
        # Conditional spectral LR relative to the exact retained photometric denominator pre
        # (matches epic211_sb_report.py when captured ~ 1 - 1e-5)
        r_cond, se_cond, lo_cond, hi_cond = odds_jackknife(y, pre)
        r_phot_full, se_phot_full, _, _ = odds_jackknife(y, phot)
        r_tp, se_tp, _, _ = odds_jackknife(y, tp)
        w = np.exp(xx - logsumexp(xx))
        w_phot = np.exp(xg - logsumexp(xg))
        ess = float(1.0 / np.sum(w * w))
        ess_phot = float(1.0 / np.sum(w_phot * w_phot))
        rows.append({
            "case": case,
            "captured": captured,
            "cond_lr": r_cond,
            "cond_se": se_cond,
            "cond_loo_min": lo_cond,
            "cond_loo_max": hi_cond,
            "cond_lr_vs_fullphot": r_phot_full,
            "ratio_vs_tp": r_tp,
            "se_vs_tp": se_tp,
            "ln_cond_lr": float(np.log(max(r_cond, 1e-300))),
            "ess": ess,
            "ess_phot": ess_phot,
            "largest_wt": float(w.max()),
            "max_lnlr": float(add.max()),
            "w_median_lnlr": float(np.interp(0.5, np.cumsum(w_phot[np.argsort(add)]), np.sort(add))),
            "q_mean_post": float(np.sum(w * a["q"].to_numpy())),
            "e_mean_post": float(np.sum(w * a["e"].to_numpy())),
        })
    return pd.DataFrame(rows)
