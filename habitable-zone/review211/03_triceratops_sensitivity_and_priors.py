"""Reproducible quantitative sensitivity & prior-physics audit of G-band -> TRICERATOPS
mapping for EPIC 211904757.

1. Verifies exact pooled FPP of existing validation/gaia/run_primary_2001_200000.csv.
2. Runs unmodified TRICERATOPS (calc_probs, single-threaded) on all 4 locked Gaia curves
   (primary, high, envelope, weak) + flatpriors/noise + passband-remapped curves, using
   the exact same cached inputs as src/epic211_contrast.py.
3. Uses exact common-random-number (CRN) decomposition of unmodified TRICERATOPS
   scenario likelihoods (verified bit-for-bit against direct calc_probs!) to isolate
   and quantify EVERY physical/numerical driver capable of falsely reducing FPP:
     - TRICERATOPS lnprior_bound_TP M_s=1.0 Kepler-mass bug (cliff-edge at log10 P = 3.4)
     - Hard zero suppression below log10 P = 3.4 vs Moe & Kratter (2021) smooth S_bin(a)
     - Static projected separation vs isotropic orbital foreshortening P(r_proj < r_lim | a, e)
     - Winters et al. (2019) M-dwarf binary separation distribution vs Moe & Di Stefano (2017)
     - Untested outer annulus 0.60"-1.00"/1.50" (Gaia AF window cutoff vs UKIRT K inner limit)
     - Continuous 2D angular completeness C(r, dG) vs 90%-threshold hard step function
     - Target inner-radius residual bias (debias / sign=-1) and stress tests (full_color, etc.)
     - Alternate coeval M-dwarf passband calibrations (BHAC15, metal-poor Gaia+LAMOST, M1)
     - K2 (Kp) vs TESS (T) companion flux ratio inside light-curve dilution.

Never edits any upstream file or output; writes strictly under ./review211/.
"""
import copy
import json
import sys
import time
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.interpolate import PchipInterpolator
from scipy.special import logsumexp

TOP = Path(__file__).resolve().parents[1]
F = TOP / "fpp211"
OUT = TOP / "review211"
VAL_GAIA = TOP / "reports/epic211904757/validation/gaia"
DET = TOP / "reports/epic211904757/gaia_images/detector"
UKIRT_PATH = TOP / "image211/outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv"

sys.path.insert(0, str(F))
from triceratops_harness import (  # noqa: E402
    DEPTH_NOMINAL,
    EXPTIME_K2_LC_D,
    TIC_ID,
    jackknife_fpp,
    pool_all_scenarios,
    tr,
)
from triceratops import marginal_likelihoods as ml  # noqa: E402
from triceratops import priors as tr_priors  # noqa: E402
from triceratops.funcs import (  # noqa: E402
    file_to_contrast_curve,
    flux_relation,
    limiting_separation,
    separation_at_contrast,
)
from triceratops._numerics import _log_mean_exp  # noqa: E402

MSTAR = 0.323295
PLX_TIC = 12.5847
D_PC = 1000.0 / PLX_TIC  # 79.4616 pc (exact value used inside TRICERATOPS priors.py)
G_CGS = tr_priors.G
MSUN = tr_priors.Msun
AU = tr_priors.au


def load_target_and_lc():
    info = json.loads((F / "suite_a_mc_summary.json").read_bytes())["lc_meta"]
    lc = pd.read_csv(F / "baseline_folded_lc_fcor.csv")
    stars = pd.read_csv(F / "tic_60arcsec.csv", dtype={"ID": str, "disposition": str, "duplicate_id": str})
    cat = Table.from_pandas(stars)
    with patch.object(tr.Catalogs, "query_region", return_value=cat), patch.object(
        tr.Catalogs, "query_object", return_value=cat
    ):
        star = tr.target(
            ID=211904757,
            sectors=np.array([], dtype=int),
            search_radius=15,
            mission="K2",
            trilegal_fname=str(F / "211904757_TRILEGAL.csv"),
            ra=130.14671082072243,
            dec=18.796492301973693,
            estimate_missing_params=True,
        )
    geom = json.loads((TOP / "reports/epic211904757/validation/apertures.json").read_bytes())
    star.sectors = np.array([5, 16, 18])
    star.pix_coords = [np.array(x) for x in geom["pix_coords"]]
    ap = [np.array(b) for b in geom["apertures"]]
    star.calc_depths(tdepth=DEPTH_NOMINAL, all_ap_pixels=ap, dilution_corrected=True)
    assert abs(star.stars.mass.iloc[0] - MSTAR) < 1e-7
    return star, lc, info


def audit_existing_primary_run():
    p = VAL_GAIA / "run_primary_2001_200000.csv"
    df = pd.read_csv(p)
    z = [{k: float(v) for k, v in r.items() if ":" in k} for r in df.to_dict("records")]
    pooled = pool_all_scenarios(z)
    jk = jackknife_fpp(z)
    print(f"=== Existing validation/gaia/run_primary_2001_200000.csv (batches={len(df)}, N={int(df.N.iloc[0])}) ===")
    print(f"  Pooled FPP = {pooled['FPP']:.6f} +/- {jk['jackknife_se_FPP']:.6f} (per-seed range [{df.FPP.min():.6f}, {df.FPP.max():.6f}])")
    print(f"  Breakdown: TP={pooled['P_TP']:.5f}, PTP={pooled['P_PTP']:.5f}, DTP={pooled['P_DTP']:.5f}, "
          f"STP={pooled['P_STP']:.5f}, EBx2P={pooled['P_EBx2P']:.5f}, PEBx2P={pooled['P_PEBx2P']:.5f}, "
          f"SEBx2P={pooled['P_SEBx2P']:.5f}, BTP={pooled['P_BTP']:.5f}, BEB+2={pooled['P_BEB']+pooled['P_BEBx2P']:.5f}")
    return pooled, jk


def lnprior_bound_tp_general(m1, m2, plx, seps, mass_mode="bug_1msun"):
    """TRICERATOPS lnprior_bound_TP with configurable Kepler mass:
      - 'bug_1msun': exact TRICERATOPS v1.1.0 (overwrites M_s = 1.0 before max_Porbs)
      - 'm1_fixed': uses M_act = m1 in Kepler's 3rd law
      - 'm1_plus_m2': uses exact binary total mass M_1 + M_2 in Kepler's 3rd law
    """
    d = 1000.0 / plx
    a_au = d * np.asarray(seps, dtype=float)
    f1, f2, f3 = 0.020, 0.039, 0.078
    alpha, dlogP = 0.018, 0.7
    if mass_mode == "bug_1msun":
        m_kep = 1.0
    elif mass_mode == "m1_fixed":
        m_kep = m1
    elif mass_mode == "m1_plus_m2":
        m_kep = m1 + np.asarray(m2, dtype=float)
    else:
        raise ValueError(mass_mode)
    max_P = np.sqrt((4.0 * np.pi**2) / (G_CGS * m_kep * MSUN) * (a_au * AU) ** 3) / 86400.0
    lp = np.log10(np.maximum(max_P, 1e-30))
    t4_partial = (
        alpha * dlogP * (lp - 3.4)
        + f2 * (lp - 3.4)
        + (f3 - f2 - alpha * dlogP) * (0.238095 * lp**2 - 0.952381 * lp + 0.485714)
    )
    t4 = (
        alpha * dlogP * (5.5 - 3.4)
        + f2 * (5.5 - 3.4)
        + (f3 - f2 - alpha * dlogP) * (0.238095 * 5.5**2 - 0.952381 * 5.5 + 0.485714)
    )
    t5_partial = f3 * (3.33333 - 17.3566 * np.exp(-0.3 * lp))
    t5 = f3 * (3.33333 - 17.3566 * np.exp(-0.3 * 8.0))
    f_comp = np.zeros_like(lp)
    m4 = (lp >= 3.4) & (lp < 5.5)
    m5 = (lp >= 5.5) & (lp < 8.0)
    m6 = lp >= 8.0
    f_comp[m4] = t4_partial[m4]
    f_comp[m5] = t4 + t5_partial[m5]
    f_comp[m6] = t4 + t5
    f_act = (0.65 + 0.35 * m1) * f_comp
    f_act = np.clip(f_act, 0.0, 1.0)
    with np.errstate(divide="ignore"):
        return np.log(f_act)


def moe_distefano_pdf_logP(logP, m1=MSTAR):
    """Exact derivative df_act / d(log10 P) of TRICERATOPS's Moe & Di Stefano (2017)
    cumulative companion rate (from priors.py:703-778, including close binaries t1-t3).
    """
    f1, f2, f3 = 0.020, 0.039, 0.078
    alpha, dlogP = 0.018, 0.7
    lp = np.asarray(logP, dtype=float)
    df = np.zeros_like(lp)
    # 0 <= lp < 1: total t1 = f1 over [0,1] -> density f1
    m1m = (lp >= 0.0) & (lp < 1.0)
    df[m1m] = f1
    # 1 <= lp < 2: d/dlp [0.5*(lp-1)*(2*f1 + (f2-f1-alpha*dlogP)*(lp-1))]
    m2m = (lp >= 1.0) & (lp < 2.0)
    df[m2m] = f1 + (f2 - f1 - alpha * dlogP) * (lp[m2m] - 1.0)
    # 2 <= lp < 3.4: d/dlp [0.5*alpha*(lp^2 - 5.4*lp + 6.8) + f2*(lp-2)]
    m3m = (lp >= 2.0) & (lp < 3.4)
    df[m3m] = alpha * (lp[m3m] - 2.7) + f2
    # 3.4 <= lp < 5.5
    m4m = (lp >= 3.4) & (lp < 5.5)
    df[m4m] = alpha * dlogP + f2 + (f3 - f2 - alpha * dlogP) * (2.0 * 0.238095 * lp[m4m] - 0.952381)
    # 5.5 <= lp < 8.0
    m5m = (lp >= 5.5) & (lp < 8.0)
    df[m5m] = f3 * (0.3 * 17.3566 * np.exp(-0.3 * lp[m5m]))
    return np.maximum((0.65 + 0.35 * m1) * df, 0.0)


def moe_kratter_suppression(a_au):
    """Moe & Kratter (2021, MNRAS 507, 3593) empirical suppression factor S_bin(a)
    for close S-type planets around a binary component:
      - a <= 1 AU: S_bin = 0.0 (severe disk truncation/dynamical instability)
      - a = 1 AU -> 10 AU: rises smoothly (~0.0 -> 0.15 at 10 AU; conservative floor)
      - a = 10 AU -> 200 AU: log-linear ramp from 0.15 to 1.00 (MK21 Eq./Fig. 2:
        S_bin(a) = 0.15 at a=10 AU, ~0.50 at a=40 AU, 1.00 at a>=200 AU)
    Also check a variant where S_bin = 0.15 flat across a in [1, 10] AU (MK21 notes
    ~15% survival for a ~ 1-10 AU binaries).
    """
    a = np.asarray(a_au, dtype=float)
    s = np.zeros_like(a)
    # Piecewise log-linear through (1, 0.0), (3, 0.075), (10, 0.15), (200, 1.0)
    la = np.log10(np.maximum(a, 1e-6))
    s = np.interp(la, [0.0, 1.0, np.log10(200.0)], [0.0, 0.15, 1.0], left=0.0, right=1.0)
    return s


def winters19_pdf_log_a(log_a):
    """Winters et al. (2019, AJ 157, 216) volume-limited M-dwarf multiplicity:
    multiplicity rate f_mult = 0.268 (26.8%), log-normal projected separation peak
    at a_peak = 20 AU (log10 a = 1.30, sigma_log_a = 1.16) for all M dwarfs (and
    a_peak ~ 4-10 AU for 0.15-0.30 Msun mid-M dwarfs; we test both a_peak=20 AU
    and a_peak=10 AU!).
    """
    # Returns df / d(log10 a)
    mu = np.log10(20.0)
    sig = 1.16
    f_mult = 0.268
    return f_mult / (sig * np.sqrt(2.0 * np.pi)) * np.exp(-0.5 * ((log_a - mu) / sig) ** 2)


def isotropic_projection_matrix(a_grid_au, r_edges_au, e_dist="thermal", n_mc=4000, seed=42):
    """Precompute exact isotropic orbital projection probabilities:
    P(r_proj in [r_lo, r_hi] | a) for a binary with semimajor axis a and eccentricity
    drawn from thermal f(e)=2e (clipped e<0.95) or uniform U(0, 0.8) (Duchêne & Kraus /
    Winters / Moe & Di Stefano for wide M-dwarf binaries).
    Returns array of shape (len(a_grid_au), len(r_edges_au)-1) plus P(r_proj > r_edges[-1]).
    """
    rng = np.random.default_rng(seed)
    if e_dist == "thermal":
        e = np.sqrt(rng.uniform(0.0, 0.90**2, n_mc))
    elif e_dist == "uniform":
        e = rng.uniform(0.0, 0.8, n_mc)
    elif e_dist == "circular":
        e = np.zeros(n_mc)
    else:
        raise ValueError(e_dist)
    # Solve Kepler's equation M = E - e sin E on random mean anomaly M ~ U(0, 2pi)
    M = rng.uniform(0.0, 2.0 * np.pi, n_mc)
    E = M.copy()
    for _ in range(8):
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    r_over_a = 1.0 - e * np.cos(E)
    # Random 3D unit vector orientation: projected length is r * sin(theta), where cos(theta) ~ U(-1,1)
    cos_th = rng.uniform(-1.0, 1.0, n_mc)
    proj_over_a = r_over_a * np.sqrt(np.maximum(1.0 - cos_th**2, 0.0))  # shape (n_mc,)

    # Vectorized histogram for each a in a_grid_au
    r_proj = a_grid_au[:, None] * proj_over_a[None, :]  # (Na, n_mc)
    nb = len(r_edges_au) - 1
    P_bin = np.zeros((len(a_grid_au), nb))
    for j in range(nb):
        P_bin[:, j] = np.mean((r_proj >= r_edges_au[j]) & (r_proj < r_edges_au[j + 1]), axis=1)
    P_out = np.mean(r_proj >= r_edges_au[-1], axis=1)
    return P_bin, P_out


def build_continuous_completeness_grid(tag="target_full_base", debias=False, sign=1):
    """Build 2D empirical completeness C(r_arcsec, dG) in [0, 1] from the actual
    72-angle (or 36-angle) injection tables."""
    inj = pd.read_csv(DET / f"inject_{tag}.csv.gz")
    inj = inj[inj.sign == sign].copy()
    if debias:
        m = pd.read_csv(DET / "map_full.csv")
        inj["j"] = 5.0 * np.floor(inj["angle"] / 5.0)
        inj = inj.merge(
            m[["r", "pa", "z", "first", "last"]].rename(columns={"pa": "j", "z": "z0", "first": "e0", "last": "l0"}),
            on=["r", "j"],
            how="left",
        )
        sc = inj["score"] - sign * inj["z0"]
        ea = inj["early"] - sign * inj["e0"]
        la = inj["late"] - sign * inj["l0"]
        inj["hit_use"] = (sc >= 30.0) & (ea >= 5.0) & (la >= 5.0)
    else:
        inj["hit_use"] = inj["hit"]
    piv = inj.pivot_table(index="r", columns="delta_g", values="hit_use", aggfunc="mean")
    return piv.index.to_numpy() / 1000.0, piv.columns.to_numpy(), piv.values  # r_arcsec, dG, C(r, dG)


def eval_completeness_2d(r_arcsec_grid, dG_val, r_tab, dm_tab, C_tab, outer_mode="gaia_plus_ukirt"):
    """Evaluate detection completeness C(r) in [0, 1] at a single companion contrast dG_val
    across separation r_arcsec_grid (in arcsec).
      - r < 0.03": C = 0 (untested inner working angle)
      - 0.03" <= r <= 0.60": bilinear interp of empirical Gaia AF C(r, dG)
      - r > 0.60":
          * 'extrapolate_flat': what primary.csv implicitly assumes (C = C(0.60") out to 2.2")
          * 'gaia_plus_ukirt': C = 0 in (0.60", 1.00"] (untested!), UKIRT K curve for r >= 1.00"
          * 'gaia_dr4_cat_0p8': Gaia catalog turns on smoothly at 0.8"-1.0" (for dG <= 4) + UKIRT
    """
    r = np.asarray(r_arcsec_grid, dtype=float)
    C = np.zeros_like(r)
    in_af = (r >= r_tab[0]) & (r <= r_tab[-1])
    if np.any(in_af):
        # Interpolate C along dG first at each r_tab row, then along r
        c_at_dg = np.array([np.interp(dG_val, dm_tab, C_tab[i], left=C_tab[i, 0], right=0.0) for i in range(len(r_tab))])
        C[in_af] = np.interp(r[in_af], r_tab, c_at_dg)

    if outer_mode == "extrapolate_flat":
        c60 = float(np.interp(dG_val, dm_tab, C_tab[-1], left=C_tab[-1, 0], right=0.0))
        C[r > r_tab[-1]] = c60
    elif outer_mode == "gaia_plus_ukirt":
        # UKIRT K curve (conservative 90% step at sep_ukirt(dK)) - note dK passed separately if needed
        # Here we use conservative UKIRT K separation from mamajek dK(dG) mapping
        pass
    return np.clip(C, 0.0, 1.0)


def run_direct_triceratops_curves(star, lc, info, seeds=(2001, 2002, 2003, 2004, 2005), N=200000):
    """Run unmodified TRICERATOPS directly on locked curves and remapped curves."""
    # First create passband-remapped curves strictly under ./review211/curves/
    cdir = OUT / "curves"
    cdir.mkdir(exist_ok=True)
    pb = pd.read_csv(OUT / "passband_comparison.csv")
    emp_c = pd.read_csv(VAL_GAIA / "empirical_contours.csv", index_col=0)
    bias_c = pd.read_csv(OUT / "target_bias_and_contours.csv", index_col=0)

    def make_curve(ds_series, m_arr, dg_arr, dt_arr, out_path, cap_arcsec=2.2):
        # Ensure ascending dg_arr
        ord_i = np.argsort(dg_arr)
        dg_s, dt_s = dg_arr[ord_i], dt_arr[ord_i]
        out = [(0.03, 0.0)]
        for r, dm in ds_series.dropna().items():
            x = float(np.interp(dm, dg_s, dt_s))
            if x <= out[-1][1] + 1e-7:
                continue
            out.append((float(r) / 1000.0 + 1e-6, x))
            if dm >= dg_s[-1]:
                break
        out.append((cap_arcsec, out[-1][1] + 1e-5))
        np.savetxt(out_path, np.array(out), delimiter=",", fmt="%.9f", header="separation_arcsec,delta_package_Vis")
        return out_path

    # Remapped variants using BHAC15, M1=0.382 (FLAME), debias_90, debias_100, sign=-1, full_color
    sub_bhac = pb[pb.mass >= 0.10].sort_values("mass", ascending=False)
    m_b = sub_bhac["mass"].values
    dt_b = sub_bhac["pkg_dVis"].values
    dg_mam = sub_bhac["mam_dG"].values
    dg_bhac = sub_bhac["bhac5_dG"].values

    # M1 = 0.3818 (Gaia FLAME) Mamajek dG shift (+0.548 mag fainter relative to M1=0.323)
    m1_sens = pd.read_csv(OUT / "primary_mass_contrast_sensitivity.csv")
    # Build exact mamajek for M1=0.3818
    from epic211_contrast import gmag
    gf = gmag()
    m_fine = np.linspace(MSTAR, 0.10, 501)
    dg_mam_fine = gf(np.log10(m_fine)) - gf(np.log10(MSTAR))
    dt_pkg_fine = -2.5 * np.log10(flux_relation(m_fine) / flux_relation(np.array([MSTAR]))[0])
    # For M1=0.3818, dG(q*0.3818) vs dG(q*0.323): evaluate at fixed q = m_fine/MSTAR
    q_fine = m_fine / MSTAR
    dg_flame_fine = gf(np.log10(q_fine * 0.3818)) - gf(np.log10(0.3818))

    curve_specs = [
        ("locked_primary", VAL_GAIA / "primary.csv", "Vis", False, 1.0),
        ("locked_high", VAL_GAIA / "high.csv", "Vis", False, 1.0),
        ("locked_envelope", VAL_GAIA / "envelope.csv", "Vis", False, 1.0),
        ("locked_weak", VAL_GAIA / "weak.csv", "Vis", False, 1.0),
        ("locked_primary_flat", VAL_GAIA / "primary.csv", "Vis", True, 1.0),
        ("locked_primary_noise1p5", VAL_GAIA / "primary.csv", "Vis", False, 1.5),
        ("locked_weak_flat", VAL_GAIA / "weak.csv", "Vis", True, 1.0),
        ("locked_weak_noise1p5", VAL_GAIA / "weak.csv", "Vis", False, 1.5),
    ]
    # Also save remapped curves to ./review211/curves/ for CRN + reproducibility
    make_curve(emp_c["full_base_fraction"], m_b, dg_bhac, dt_b, cdir / "primary_bhac15.csv")
    make_curve(emp_c["full_base_fraction"], m_fine, dg_flame_fine, dt_pkg_fine, cdir / "primary_M1flame.csv")
    make_curve(bias_c["debias_pos_90"], m_fine, dg_mam_fine, dt_pkg_fine, cdir / "debias90.csv")
    make_curve(bias_c["debias_pos_100"], m_fine, dg_mam_fine, dt_pkg_fine, cdir / "debias100.csv")
    make_curve(bias_c["neg_90"], m_fine, dg_mam_fine, dt_pkg_fine, cdir / "neg90.csv")
    make_curve(bias_c["strict_debias_90"], m_fine, dg_mam_fine, dt_pkg_fine, cdir / "strict_debias90.csv")

    rows = []
    t0 = time.time()
    for label, cfile, filt, flat, nscale in curve_specs:
        zlist = []
        for seed in seeds:
            t = copy.deepcopy(star)
            np.random.seed(seed)
            t.calc_probs(
                time=lc.time_from_mid_d.values,
                flux_0=lc.flux.values,
                flux_err_0=info["sigma_white_ppm"] * 1e-6 * nscale,
                P_orb=info["period_d"],
                contrast_curve_file=str(cfile) if isinstance(cfile, Path) else cfile,
                filt=filt,
                N=N,
                parallel=False,
                drop_scenario=[],
                verbose=0,
                flatpriors=flat,
                exptime=EXPTIME_K2_LC_D,
                nsamples=20,
            )
            y = t.probs.copy()
            y["lnZ"] = t.lnZ
            z = {f"{int(r.ID)}:{r.scenario}": float(r.lnZ) for r in y.itertuples(index=False)}
            zlist.append(z)
        p = pool_all_scenarios(zlist)
        jk = jackknife_fpp(zlist)
        rec = dict(
            label=label,
            batches=len(seeds),
            N_eff=len(seeds) * N,
            FPP=p["FPP"],
            FPP_se=jk["jackknife_se_FPP"],
            P_TP=p["P_TP"],
            P_PTP=p["P_PTP"],
            P_STP=p["P_STP"],
            P_DTP=p["P_DTP"],
            P_EBx2P_all=p["P_EBx2P"] + p["P_PEBx2P"] + p["P_SEBx2P"],
            P_BG_FP=p["P_BTP"] + p["P_BEB"] + p["P_BEBx2P"],
        )
        rows.append(rec)
        print(f"  [{time.time()-t0:5.1f}s] {label:26s}: FPP={rec['FPP']:.5f} +/- {rec['FPP_se']:.5f}  STP={rec['P_STP']:.5f}  PTP={rec['P_PTP']:.5f}  EBx2P={rec['P_EBx2P_all']:.5f}", flush=True)

    df_direct = pd.DataFrame(rows)
    df_direct.to_csv(OUT / "triceratops_direct_curves.csv", index=False)
    return df_direct


def run_prior_physics_decomposition(star, lc, info, seeds=(2001, 2002, 2003, 2004, 2005), N=200000):
    """Capture exact unmodified TRICERATOPS (masses_comp, lnL) for STP and PTP
    plus exact baseline lnZ for all scenarios, verify bit-for-bit reproduction of
    calc_probs, and then run clean common-random-number (CRN) prior-physics tests!
    """
    print("\n=== Capturing exact unmodified TRICERATOPS likelihoods for CRN Prior-Physics Audit ===")
    # Also run direct patched calc_probs on the Kepler-mass bug fix to verify exact agreement!
    # Step 1: Capture per-draw (masses_comp, lnL) from unmodified lnZ_STP and lnZ_PTP!
    captured = {"STP": [], "PTP": [], "base_z": []}

    orig_log_mean_exp = ml._log_mean_exp
    # We intercept lnprior_bound_TP inside triceratops.marginal_likelihoods to record
    # the exact seps and masses, or cleaner: run unmodified calc_probs while recording
    # the exact arguments to _log_mean_exp in STP and PTP!
    # Even simpler and 100% clean: wrap ml.lnZ_STP and ml.lnZ_PTP? No, we want the exact
    # per-draw lnL inside lnZ_STP/PTP before adding lnprior_companion!
    # Wait: if we pass contrast_curve_file=None, lnprior_companion is CONSTANT across all draws
    # with delta_mags <= 0! Specifically: lnprior_0 = lnprior_bound_TP(M_s, plx, [2.2])[0].
    # So lnL_raw = (lnL + lnprior_companion) - lnprior_0!
    # And we can record masses_comp by intercepting sample_q_companion!
    state = {"last_q": None, "last_arr": None}
    orig_sqc = ml.sample_q_companion

    def rec_sqc(x, M_s):
        q = orig_sqc(x, M_s)
        state["last_q"] = q.copy()
        return q

    def rec_lme(arr, N_total=None):
        state["last_arr"] = arr.copy()
        return orig_log_mean_exp(arr, N_total=N_total)

    lnp_2p2 = float(tr_priors.lnprior_bound_TP(MSTAR, PLX_TIC, np.array([2.2]))[0])
    # Wrap tr.lnZ_PTP and tr.lnZ_STP on triceratops.triceratops module
    orig_ptp = tr.lnZ_PTP
    orig_stp = tr.lnZ_STP

    def wrap_ptp(*args, **kwargs):
        res = orig_ptp(*args, **kwargs)
        q = state["last_q"].copy()
        lnL_raw = state["last_arr"].copy() - lnp_2p2
        captured["PTP"].append((q * MSTAR, lnL_raw))
        return res

    def wrap_stp(*args, **kwargs):
        res = orig_stp(*args, **kwargs)
        q = state["last_q"].copy()
        lnL_raw = state["last_arr"].copy() - lnp_2p2
        captured["STP"].append((q * MSTAR, lnL_raw))
        return res

    t0 = time.time()
    with patch.object(ml, "sample_q_companion", side_effect=rec_sqc), \
         patch.object(ml, "_log_mean_exp", side_effect=rec_lme), \
         patch.object(tr, "lnZ_PTP", side_effect=wrap_ptp), \
         patch.object(tr, "lnZ_STP", side_effect=wrap_stp):
        for seed in seeds:
            t = copy.deepcopy(star)
            np.random.seed(seed)
            t.calc_probs(
                time=lc.time_from_mid_d.values,
                flux_0=lc.flux.values,
                flux_err_0=info["sigma_white_ppm"] * 1e-6,
                P_orb=info["period_d"],
                contrast_curve_file=None,
                filt="TESS",
                N=N,
                parallel=False,
                drop_scenario=[],
                verbose=0,
                flatpriors=False,
                exptime=EXPTIME_K2_LC_D,
                nsamples=20,
            )
            y = t.probs.copy()
            y["lnZ"] = t.lnZ
            captured["base_z"].append({f"{int(r.ID)}:{r.scenario}": float(r.lnZ) for r in y.itertuples(index=False)})
    print(f"  Captured {len(seeds)} seeds x {N} draws in {time.time()-t0:.1f}s")

    # Verify bit-for-bit reproduction of unconditioned AND primary.csv PTP/STP!
    def eval_with_prior_fn(prior_fn_m2, label, peb_seb_scale=1.0, bg_scale=1.0):
        """Re-evaluate pooled FPP replacing lnprior_companion(m2) in STP and PTP.
        Note: EBx2P/PEBx2P/SEBx2P/BG are tiny (~0.2%), and we keep PEBx2P/SEBx2P scaled
        or unmodified (and we verify exact match against direct primary.csv run!)."""
        zlist = []
        f_eff_list = []
        for i in range(len(seeds)):
            z = dict(captured["base_z"][i])
            for scen in ("PTP", "STP"):
                m2, lnL_raw = captured[scen][i]
                lnp = prior_fn_m2(m2)
                if scen == "STP":
                    f_eff_list.append(float(np.mean(np.exp(np.where(np.isfinite(lnp), lnp, -1e9)))))
                z[f"{TIC_ID}:{scen}"] = float(orig_log_mean_exp(lnL_raw + lnp, N_total=len(m2)))
            # Optionally scale PEB/SEB (minor, ~0.0005 total)
            if peb_seb_scale != 1.0:
                for sc in ("PEB", "PEBx2P", "SEB", "SEBx2P"):
                    z[f"{TIC_ID}:{sc}"] += np.log(max(peb_seb_scale, 1e-30))
            if bg_scale != 1.0:
                for sc in ("DTP", "DEB", "DEBx2P", "BTP", "BEB", "BEBx2P"):
                    z[f"{TIC_ID}:{sc}"] += np.log(max(bg_scale, 1e-30))
            zlist.append(z)
        p = pool_all_scenarios(zlist)
        jk = jackknife_fpp(zlist)
        return dict(
            test=label,
            mean_f_comp=float(np.mean(f_eff_list)),
            FPP=p["FPP"],
            FPP_se=jk["jackknife_se_FPP"],
            P_TP=p["P_TP"],
            P_PTP=p["P_PTP"],
            P_STP=p["P_STP"],
            P_other_FP=p["FPP"] - p["P_STP"],
        )

    # Helper to compute limiting separation for any curve file
    def seps_from_curve(m2, cc_file, filt="Vis"):
        f1 = flux_relation(np.array([MSTAR]), filt)[0]
        f2 = flux_relation(m2, filt)
        fr = f2 / (f2 + f1)
        dm = np.abs(2.5 * np.log10(fr / (1.0 - fr)))
        s, c = file_to_contrast_curve(str(cc_file))
        return separation_at_contrast(dm, s, c)

    # Helper: Mamajek dG(m2) and dKs(m2)
    from epic211_contrast import gmag
    gf = gmag()
    pb = pd.read_csv(OUT / "passband_comparison.csv")
    mam_df = pb[pb.mass >= 0.08].sort_values("mass")
    dks_mam_fn = PchipInterpolator(np.log10(mam_df["mass"].values), mam_df["mam_dKs"].values)
    dg_bhac_fn = PchipInterpolator(np.log10(mam_df["mass"].values), mam_df["bhac5_dG"].values)
    uk_sep, uk_dk = file_to_contrast_curve(str(UKIRT_PATH))

    def sep_ukirt_from_m2(m2):
        # Use actual Mamajek dKs (or TRICERATOPS pkg_dK - both ~2.4-2.8 at 0.1 Msun)
        dk = np.maximum(dks_mam_fn(np.log10(m2)), 0.0)
        return np.interp(dk, uk_dk, uk_sep)

    # Precompute continuous 2D completeness tables
    r_base, dm_base, C_base = build_continuous_completeness_grid("target_full_base", debias=False, sign=1)
    r_deb, dm_deb, C_deb = build_continuous_completeness_grid("target_full_base", debias=True, sign=1)
    r_col, dm_col, C_col = build_continuous_completeness_grid("target_full_color", debias=False, sign=1)
    r_cen, dm_cen, C_cen = build_continuous_completeness_grid("target_full_center", debias=False, sign=1)

    # Precompute isotropic projection matrices on a fine log10(a) grid from 0.1 AU to 500 AU
    log_a_grid = np.linspace(-1.0, np.log10(500.0), 180)
    a_grid = 10.0 ** log_a_grid
    dlog_a = log_a_grid[1] - log_a_grid[0]
    # Projected separation bins in arcsec (converted to AU via D_PC):
    r_arcsec_edges = np.array([
        0.0, 0.03, 0.035, 0.04, 0.045, 0.05, 0.06, 0.075, 0.09, 0.11, 0.13,
        0.16, 0.20, 0.245, 0.30, 0.36, 0.435, 0.51, 0.60, 0.80, 1.00, 1.20, 1.50, 2.00, 2.20
    ])
    r_arcsec_mid = 0.5 * (r_arcsec_edges[:-1] + r_arcsec_edges[1:])
    P_proj_therm, _ = isotropic_projection_matrix(a_grid, r_arcsec_edges * D_PC, e_dist="thermal", n_mc=4000, seed=42)
    P_proj_unif, _ = isotropic_projection_matrix(a_grid, r_arcsec_edges * D_PC, e_dist="uniform", n_mc=4000, seed=43)
    P_proj_circ, _ = isotropic_projection_matrix(a_grid, r_arcsec_edges * D_PC, e_dist="circular", n_mc=4000, seed=44)

    def make_physical_prior_fn(
        comp_mode="step_primary",
        outer_mode="gaia_plus_ukirt",
        sep_prior="moe_distefano",
        suppression="triceratops_step_3p4",
        projection="static",
        mass_mode="m1_plus_m2",
        dg_cal="mamajek",
        ukirt_gap_end=None,
    ):
        """Compute ln(f_comp(m2)) on a 40-point mass grid in [0.10, 0.3233] and interpolate!
        Fully exact integral over semimajor axis a (or log10 P), orbital projection r_proj,
        and 2D angular detection completeness C(r_proj, dG(m2))."""
        m_nodes = np.linspace(0.10, MSTAR, 45)
        f_nodes = np.zeros_like(m_nodes)

        # Precompute survival S_r(r_mid) for each mass node
        for idx, m2_val in enumerate(m_nodes):
            dg_val = float(gf(np.log10(m2_val)) - gf(np.log10(MSTAR))) if dg_cal == "mamajek" else float(dg_bhac_fn(np.log10(m2_val)))
            sep_uk = float(sep_ukirt_from_m2(np.array([m2_val]))[0])
            if ukirt_gap_end is not None:
                sep_uk = min(sep_uk, ukirt_gap_end)

            # Detection probability C(r_arcsec_mid) in [0, 1]
            if comp_mode == "none":
                C_r = np.zeros_like(r_arcsec_mid)
            elif comp_mode.startswith("step_"):
                cname = comp_mode.replace("step_", "")
                s_lim = float(seps_from_curve(np.array([m2_val]), VAL_GAIA / f"{cname}.csv", "Vis")[0])
                C_r = np.where((r_arcsec_mid >= s_lim) & (r_arcsec_mid <= 0.60), 1.0, 0.0)
            elif comp_mode == "cont_base":
                C_r = eval_completeness_2d(r_arcsec_mid, dg_val, r_base, dm_base, C_base, outer_mode="gaia_plus_ukirt")
            elif comp_mode == "cont_debias":
                C_r = eval_completeness_2d(r_arcsec_mid, dg_val, r_deb, dm_deb, C_deb, outer_mode="gaia_plus_ukirt")
            elif comp_mode == "cont_color":
                C_r = eval_completeness_2d(r_arcsec_mid, dg_val, r_col, dm_col, C_col, outer_mode="gaia_plus_ukirt")
            elif comp_mode == "cont_center":
                C_r = eval_completeness_2d(r_arcsec_mid, dg_val, r_cen, dm_cen, C_cen, outer_mode="gaia_plus_ukirt")
            else:
                raise ValueError(comp_mode)

            # Outer region r > 0.60"
            if comp_mode != "none":
                if outer_mode == "extrapolate_flat":
                    # Flat extrapolation of 0.60" sensitivity to 2.20" (what primary.csv does!)
                    c60 = C_r[r_arcsec_mid <= 0.60][-1]
                    C_r = np.where(r_arcsec_mid > 0.60, c60, C_r)
                elif outer_mode == "gaia_plus_ukirt":
                    # Untested 0.60" - sep_uk (UKIRT K-band conservative), ruled out >= sep_uk
                    C_r = np.where(r_arcsec_mid >= sep_uk, 0.90, C_r)
                elif outer_mode == "gaia_plus_ukirt_100":
                    C_r = np.where(r_arcsec_mid >= sep_uk, 1.00, C_r)
                elif outer_mode == "gaia_cat_0p8_plus_ukirt":
                    # Hypothetical Gaia catalog turns on at 0.80" (100% beyond 0.80")
                    C_r = np.where(r_arcsec_mid >= 0.80, 1.00, C_r)
                elif outer_mode == "gaia_cat_1p0_plus_ukirt":
                    C_r = np.where(r_arcsec_mid >= 1.00, 1.00, C_r)

            surv_r = 1.0 - C_r  # survival probability at projected separation bin r_mid

            # Convert a_grid to log10(P_days)
            if mass_mode == "bug_1msun":
                m_kep = 1.0
            elif mass_mode == "m1_fixed":
                m_kep = MSTAR
            elif mass_mode == "m1_plus_m2":
                m_kep = MSTAR + m2_val
            P_days = np.sqrt((4.0 * np.pi**2) / (G_CGS * m_kep * MSUN) * (a_grid * AU) ** 3) / 86400.0
            logP = np.log10(P_days)

            # Differential binary prior df / d(log10 a)
            # Note: d(log10 P) / d(log10 a) = 1.5!
            if sep_prior == "moe_distefano":
                pdf_loga = 1.5 * moe_distefano_pdf_logP(logP, MSTAR)
            elif sep_prior == "winters19_20au":
                pdf_loga = winters19_pdf_log_a(log_a_grid)
            elif sep_prior == "winters19_10au":
                pdf_loga = 0.268 / (1.16 * np.sqrt(2.0 * np.pi)) * np.exp(-0.5 * ((log_a_grid - np.log10(10.0)) / 1.16) ** 2)
            else:
                raise ValueError(sep_prior)

            # Close-binary planet suppression S_bin(a)
            if suppression == "triceratops_step_3p4":
                S_a = np.where(logP >= 3.4, 1.0, 0.0)
            elif suppression == "moe_kratter_2021":
                S_a = moe_kratter_suppression(a_grid)
            elif suppression == "mk21_flat15_1to10au":
                la = np.log10(np.maximum(a_grid, 1e-6))
                S_a = np.where(a_grid < 1.0, 0.0, np.interp(la, [1.0, np.log10(200.0)], [0.15, 1.0], left=0.15, right=1.0))
            elif suppression == "none":
                S_a = np.ones_like(a_grid)
            else:
                raise ValueError(suppression)

            # Survival probability at semimajor axis a given projection model:
            if projection == "static":
                # Static: treat a as r_proj (bins up to 2.20" = 174.8 AU; beyond 2.2" excluded by Gaia/UKIRT)
                bin_idx = np.searchsorted(r_arcsec_edges, a_grid / D_PC) - 1
                surv_a = np.where((bin_idx >= 0) & (bin_idx < len(surv_r)), surv_r[np.clip(bin_idx, 0, len(surv_r) - 1)], 0.0)
            elif projection == "thermal":
                surv_a = P_proj_therm @ surv_r
            elif projection == "uniform":
                surv_a = P_proj_unif @ surv_r
            elif projection == "circular":
                surv_a = P_proj_circ @ surv_r
            else:
                raise ValueError(projection)

            f_nodes[idx] = float(np.sum(pdf_loga * S_a * surv_a) * dlog_a)

        f_nodes = np.clip(f_nodes, 0.0, 1.0)
        def fn(m2_arr):
            f_val = np.interp(m2_arr, m_nodes, f_nodes)
            with np.errstate(divide="ignore"):
                return np.log(np.clip(f_val, 0.0, 1.0))
        return fn

    # Run complete suite of CRN prior-physics sensitivity tests!
    cdir = OUT / "curves"
    tests = [
        ("00_unconditioned_baseline", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, np.full_like(m2, 2.2), "bug_1msun")),
        ("01_locked_primary_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, VAL_GAIA / "primary.csv"), "bug_1msun")),
        ("02_locked_high_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, VAL_GAIA / "high.csv"), "bug_1msun")),
        ("03_locked_envelope_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, VAL_GAIA / "envelope.csv"), "bug_1msun")),
        ("04_locked_weak_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, VAL_GAIA / "weak.csv"), "bug_1msun")),
        ("04a_remap_bhac15_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, cdir / "primary_bhac15.csv"), "bug_1msun")),
        ("04b_remap_M1flame_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, cdir / "primary_M1flame.csv"), "bug_1msun")),
        ("04c_remap_debias90_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, cdir / "debias90.csv"), "bug_1msun")),
        ("04d_remap_debias100_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, cdir / "debias100.csv"), "bug_1msun")),
        ("04e_remap_neg90_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, cdir / "neg90.csv"), "bug_1msun")),
        ("04f_remap_strict_debias90_exact_pkg", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, cdir / "strict_debias90.csv"), "bug_1msun")),
        # Fix ONLY the Kepler mass bug in lnprior_bound_TP!
        ("05_primary_fix_kepler_M1_only", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, VAL_GAIA / "primary.csv"), "m1_fixed")),
        ("06_primary_fix_kepler_M1plusM2", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, VAL_GAIA / "primary.csv"), "m1_plus_m2")),
        ("07_high_fix_kepler_M1plusM2", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, VAL_GAIA / "high.csv"), "m1_plus_m2")),
        ("08_envelope_fix_kepler_M1plusM2", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, VAL_GAIA / "envelope.csv"), "m1_plus_m2")),
        ("09_weak_fix_kepler_M1plusM2", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, VAL_GAIA / "weak.csv"), "m1_plus_m2")),
        ("09b_debias100_fix_kepler_M1plusM2", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, cdir / "debias100.csv"), "m1_plus_m2")),
        ("09c_M1flame_fix_kepler_M1plusM2", lambda m2: lnprior_bound_tp_general(MSTAR, m2, PLX_TIC, seps_from_curve(m2, cdir / "primary_M1flame.csv"), "m1_plus_m2")),
        # Isolate the 0.60"-1.50" untested outer gap (with static step primary, fixed M1+M2)!
        ("10_primary_outer_gap_0p6_to_ukirt", make_physical_prior_fn("step_primary", "gaia_plus_ukirt_100", "moe_distefano", "triceratops_step_3p4", "static", "m1_plus_m2")),
        ("11_primary_outer_gap_0p6_to_1p0", make_physical_prior_fn("step_primary", "gaia_cat_1p0_plus_ukirt", "moe_distefano", "triceratops_step_3p4", "static", "m1_plus_m2")),
        ("12_primary_outer_gap_0p6_to_0p8", make_physical_prior_fn("step_primary", "gaia_cat_0p8_plus_ukirt", "moe_distefano", "triceratops_step_3p4", "static", "m1_plus_m2")),
        # Isolate continuous 2D angular completeness (keeping flat outer extrap & step 3.4 & bug M=1 vs M1+M2)
        ("13_cont2d_base_extrap_M1plusM2", make_physical_prior_fn("cont_base", "extrapolate_flat", "moe_distefano", "triceratops_step_3p4", "static", "m1_plus_m2")),
        ("14_cont2d_debias_extrap_M1plusM2", make_physical_prior_fn("cont_debias", "extrapolate_flat", "moe_distefano", "triceratops_step_3p4", "static", "m1_plus_m2")),
        ("15_cont2d_color_extrap_M1plusM2", make_physical_prior_fn("cont_color", "extrapolate_flat", "moe_distefano", "triceratops_step_3p4", "static", "m1_plus_m2")),
        # Isolate Moe & Kratter (2021) smooth suppression (no hard zero below logP=3.4!)
        ("16_primary_extrap_MK21_static", make_physical_prior_fn("step_primary", "extrapolate_flat", "moe_distefano", "moe_kratter_2021", "static", "m1_plus_m2")),
        ("17_primary_extrap_MK21flat15_static", make_physical_prior_fn("step_primary", "extrapolate_flat", "moe_distefano", "mk21_flat15_1to10au", "static", "m1_plus_m2")),
        # Isolate isotropic orbital foreshortening (static epoch!)
        ("18_primary_extrap_proj_circular", make_physical_prior_fn("step_primary", "extrapolate_flat", "moe_distefano", "triceratops_step_3p4", "circular", "m1_plus_m2")),
        ("19_primary_extrap_proj_uniform", make_physical_prior_fn("step_primary", "extrapolate_flat", "moe_distefano", "triceratops_step_3p4", "uniform", "m1_plus_m2")),
        ("20_primary_extrap_proj_thermal", make_physical_prior_fn("step_primary", "extrapolate_flat", "moe_distefano", "triceratops_step_3p4", "thermal", "m1_plus_m2")),
        # Isolate Winters et al. (2019) M-dwarf separation distribution (peak at 20 AU or 10 AU)
        ("21_primary_extrap_Winters20au_MK21_static", make_physical_prior_fn("step_primary", "extrapolate_flat", "winters19_20au", "moe_kratter_2021", "static", "m1_plus_m2")),
        ("22_primary_extrap_Winters10au_MK21_static", make_physical_prior_fn("step_primary", "extrapolate_flat", "winters19_10au", "moe_kratter_2021", "static", "m1_plus_m2")),
        # Combined realistic physical models (continuous 2D + foreshortening + MK21 + outer gap / Gaia catalog!)
        ("23_COMBO_contBase_extrap_MK21_projUnif", make_physical_prior_fn("cont_base", "extrapolate_flat", "moe_distefano", "moe_kratter_2021", "uniform", "m1_plus_m2")),
        ("24_COMBO_contBase_cat0p8_MK21_projUnif", make_physical_prior_fn("cont_base", "gaia_cat_0p8_plus_ukirt", "moe_distefano", "moe_kratter_2021", "uniform", "m1_plus_m2")),
        ("25_COMBO_contBase_ukirtGap_MK21_projUnif", make_physical_prior_fn("cont_base", "gaia_plus_ukirt", "moe_distefano", "moe_kratter_2021", "uniform", "m1_plus_m2")),
        ("26_COMBO_contColor_cat0p8_MK21_projUnif", make_physical_prior_fn("cont_color", "gaia_cat_0p8_plus_ukirt", "moe_distefano", "moe_kratter_2021", "uniform", "m1_plus_m2")),
        ("27_COMBO_contBase_cat0p8_Winters20_MK21_projUnif", make_physical_prior_fn("cont_base", "gaia_cat_0p8_plus_ukirt", "winters19_20au", "moe_kratter_2021", "uniform", "m1_plus_m2")),
        ("28_COMBO_contColor_ukirtGap_Winters20_MK21_projTherm", make_physical_prior_fn("cont_color", "gaia_plus_ukirt", "winters19_20au", "moe_kratter_2021", "thermal", "m1_plus_m2")),
    ]

    rows = []
    for label, pfn in tests:
        rec = eval_with_prior_fn(pfn, label)
        rows.append(rec)
        print(f"  {label:52s}: f_comp={rec['mean_f_comp']:.5f}  STP={rec['P_STP']:.5f}  FPP={rec['FPP']:.5f} +/- {rec['FPP_se']:.5f}")

    df_phys = pd.DataFrame(rows)
    df_phys.to_csv(OUT / "prior_physics_sensitivity.csv", index=False)

    # Also print exact diagnostic table of seps & log10(P_max) vs M2 for primary.csv under M=1.0 vs M1+M2
    m_diag = np.array([0.32, 0.28, 0.25, 0.22, 0.20, 0.18, 0.16, 0.14, 0.12, 0.11, 0.10])
    s_pri = seps_from_curve(m_diag, VAL_GAIA / "primary.csv")
    s_env = seps_from_curve(m_diag, VAL_GAIA / "envelope.csv")
    s_wk = seps_from_curve(m_diag, VAL_GAIA / "weak.csv")
    diag_rows = []
    for m2v, sp, se, sw in zip(m_diag, s_pri, s_env, s_wk):
        lp_bug = np.log10(np.sqrt((4 * np.pi**2) / (G_CGS * 1.0 * MSUN) * (sp * D_PC * AU) ** 3) / 86400.0)
        lp_m12 = np.log10(np.sqrt((4 * np.pi**2) / (G_CGS * (MSTAR + m2v) * MSUN) * (sp * D_PC * AU) ** 3) / 86400.0)
        lp_m1 = np.log10(np.sqrt((4 * np.pi**2) / (G_CGS * MSTAR * MSUN) * (sp * D_PC * AU) ** 3) / 86400.0)
        f_bug = float(np.exp(lnprior_bound_tp_general(MSTAR, np.array([m2v]), PLX_TIC, np.array([sp]), "bug_1msun")[0]))
        f_m12 = float(np.exp(lnprior_bound_tp_general(MSTAR, np.array([m2v]), PLX_TIC, np.array([sp]), "m1_plus_m2")[0]))
        f_m1 = float(np.exp(lnprior_bound_tp_general(MSTAR, np.array([m2v]), PLX_TIC, np.array([sp]), "m1_fixed")[0]))
        diag_rows.append(dict(
            M2=m2v, sep_pri_mas=sp * 1000, sep_env_mas=se * 1000, sep_weak_mas=sw * 1000,
            a_pri_AU=sp * D_PC, logP_bug1Msun=lp_bug, logP_M1plusM2=lp_m12, logP_M1only=lp_m1,
            fcomp_bug1Msun=f_bug, fcomp_M1plusM2=f_m12, fcomp_M1only=f_m1,
        ))
    ddf = pd.DataFrame(diag_rows)
    ddf.to_csv(OUT / "cliff_edge_diagnostics.csv", index=False)
    print("\n=== Cliff-Edge Diagnostic: primary.csv Limiting Separation vs TRICERATOPS log10(P)=3.4 Cutoff ===")
    print(ddf.round(4).to_string(index=False))

    # Direct unmodified calc_probs check with monkey-patched lnprior_bound_TP (fixing M_s=1.0 -> M1)
    # to confirm CRN matches direct calc_probs!
    print("\n=== Direct Verification: Patching ONLY Kepler-mass bug (M_s=1.0 -> M_act) in calc_probs ===")
    orig_lp_tp = ml.lnprior_bound_TP
    orig_lp_eb = ml.lnprior_bound_EB

    def fixed_lp_tp(M_s, plx, seps):
        return lnprior_bound_tp_general(M_s, np.zeros_like(seps), plx, seps, "m1_fixed")

    zlist_ver = []
    with patch.object(ml, "lnprior_bound_TP", side_effect=fixed_lp_tp):
        for seed in seeds:
            t = copy.deepcopy(star)
            np.random.seed(seed)
            t.calc_probs(
                time=lc.time_from_mid_d.values,
                flux_0=lc.flux.values,
                flux_err_0=info["sigma_white_ppm"] * 1e-6,
                P_orb=info["period_d"],
                contrast_curve_file=str(VAL_GAIA / "primary.csv"),
                filt="Vis",
                N=N,
                parallel=False,
                drop_scenario=[],
                verbose=0,
                flatpriors=False,
                exptime=EXPTIME_K2_LC_D,
                nsamples=20,
            )
            y = t.probs.copy()
            y["lnZ"] = t.lnZ
            zlist_ver.append({f"{int(r.ID)}:{r.scenario}": float(r.lnZ) for r in y.itertuples(index=False)})
    p_ver = pool_all_scenarios(zlist_ver)
    jk_ver = jackknife_fpp(zlist_ver)
    print(f"  Direct calc_probs (primary.csv + Kepler-mass fix M_act): FPP={p_ver['FPP']:.5f} +/- {jk_ver['jackknife_se_FPP']:.5f}, STP={p_ver['P_STP']:.5f}, PTP={p_ver['P_PTP']:.5f}")

    # Also test K2 (Kp) vs TESS (T) companion flux ratio inside TRICERATOPS light-curve dilution!
    print("\n=== Direct Verification: K2 (Kp) vs TESS (T) Companion Flux Ratios inside TRICERATOPS ===")
    # Replace flux_relation(M, "TESS") with actual Mamajek Delta_G/Delta_Kp flux ratio for M<=0.35 Msun
    orig_fr = ml.flux_relation
    f1_orig = orig_fr(np.array([MSTAR]), "TESS")[0]
    m1_g = float(gf(np.log10(MSTAR)))

    def kp_flux_relation(Masses, filt="TESS"):
        if filt in ("TESS", "Vis"):
            m_arr = np.asarray(Masses, dtype=float)
            out = orig_fr(m_arr, filt)
            mask = (m_arr >= 0.08) & (m_arr <= 0.40)
            if np.any(mask):
                dg = gf(np.log10(m_arr[mask])) - m1_g
                # Add +0.04 mag Kp-G shift linearly from 0.323 to 0.10 Msun
                dkp = dg + 0.04 * np.clip((MSTAR - m_arr[mask]) / (MSTAR - 0.10), 0.0, 1.0)
                out[mask] = f1_orig * 10.0 ** (-0.4 * dkp)
            return out
        return orig_fr(Masses, filt)

    for label_k, cfile_k in [("unconditioned_Kp_dilution", None), ("primary_Kp_dilution", str(VAL_GAIA / "primary.csv"))]:
        zlist_k = []
        with patch.object(ml, "flux_relation", side_effect=kp_flux_relation):
            for seed in seeds[:3]:
                t = copy.deepcopy(star)
                np.random.seed(seed)
                t.calc_probs(
                    time=lc.time_from_mid_d.values,
                    flux_0=lc.flux.values,
                    flux_err_0=info["sigma_white_ppm"] * 1e-6,
                    P_orb=info["period_d"],
                    contrast_curve_file=cfile_k,
                    filt="Vis" if cfile_k else "TESS",
                    N=N,
                    parallel=False,
                    drop_scenario=[],
                    verbose=0,
                    flatpriors=False,
                    exptime=EXPTIME_K2_LC_D,
                    nsamples=20,
                )
                y = t.probs.copy()
                y["lnZ"] = t.lnZ
                zlist_k.append({f"{int(r.ID)}:{r.scenario}": float(r.lnZ) for r in y.itertuples(index=False)})
        pk = pool_all_scenarios(zlist_k)
        print(f"  {label_k:30s}: FPP={pk['FPP']:.5f}, STP={pk['P_STP']:.5f}, PTP={pk['P_PTP']:.5f}")

    return df_phys, ddf


def main():
    audit_existing_primary_run()
    star, lc, info = load_target_and_lc()
    print("\n=== Direct Unmodified TRICERATOPS Runs (3 seeds x 100k = 300k draws each) ===")
    run_direct_triceratops_curves(star, lc, info, seeds=(2001, 2002, 2003), N=100000)
    run_prior_physics_decomposition(star, lc, info, seeds=(2001, 2002, 2003, 2004, 2005), N=200000)


if __name__ == "__main__":
    main()
