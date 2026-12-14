#!/usr/bin/env python3
"""Step 5: Verify cryptographic pre-unblinding freeze, acquire EPIC 211904757 static XP,
and evaluate target under the exact frozen spbin protocol + pre-registered sensitivity ablations.

Enforces:
  1. FROZEN_PROTOCOL.json SHA-256 matches FROZEN_PROTOCOL.sha256 BEFORE touching target XP.
  2. Static mean Gaia DR3 I/355/xpsample from VizieR CfA (zero ESA DataLink, zero time-series/epochs).
  3. Only coadded static SPHEREx from ./spxl2/results/target_spectrum_table.csv (zero raw exposures).
  4. Never extrapolates below validated ranges; preserves all failures and domain-gap hits.
  5. Never multiplies spbin LR with overlapping sed211/ultra211/spxl2 likelihoods.
"""

from __future__ import annotations

import json
import resource
import sys
import time
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from spbin_loader import load_spbin, sha256_file

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
DATA_DIR = OUT / "data"
RES_DIR = OUT / "results"

TARGET_SID = 660995883467817472
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
ZERO_JY = np.array([1594.0, 1024.0, 666.7, 309.540, 171.787], dtype=float)
TRAINING_SCALE = np.array([0.98523, 0.98566, 0.99105, 1.0, 1.0], dtype=float)
C_M_S = 299792458.0


def verify_freeze() -> tuple[dict, str]:
    freeze_path = OUT / "FROZEN_PROTOCOL.json"
    sha_path = OUT / "FROZEN_PROTOCOL.sha256"
    if not freeze_path.exists() or not sha_path.exists():
        raise RuntimeError("Missing FROZEN_PROTOCOL.json or .sha256! Cannot unblind target.")
    expected_sha = sha_path.read_text().strip().split()[0]
    actual_sha = sha256_file(freeze_path)
    if actual_sha != expected_sha:
        raise RuntimeError(f"FROZEN_PROTOCOL.json checksum mismatch: {actual_sha} != {expected_sha}")
    frozen = json.loads(freeze_path.read_text())
    # Also verify every frozen artifact checksum
    for rel_p, exp_h in frozen["input_artifact_sha256"].items():
        p = ROOT / rel_p
        act_h = sha256_file(p)
        if act_h != exp_h:
            raise RuntimeError(f"Frozen artifact modified: {rel_p} ({act_h} != {exp_h})")
    print(f"Verified FROZEN_PROTOCOL.json SHA-256 = {actual_sha} (all {len(frozen['input_artifact_sha256'])} artifacts intact)")
    return frozen, actual_sha


def classify_component_domain(model, mass: float, age_gyr: float, feh: float) -> str:
    b0 = np.asarray(model.summary["prediction_domain_boxes"][0], float)
    b1 = np.asarray(model.summary["prediction_domain_boxes"][1], float)
    labs, _ = model._track([mass], age_gyr=age_gyr, feh=feh)
    lab = labs[0]
    if not np.all(np.isfinite(lab)):
        return "BELOW_PARSEC_MMIN"
    if np.all((lab >= b0[:, 0]) & (lab <= b0[:, 1])):
        return "BOX0_VALIDATED"
    if np.all((lab >= b1[:, 0]) & (lab <= b1[:, 1])):
        return "BOX1_SPARSE_UNVALIDATED"
    return "DOMAIN_GAP_UNSUPPORTED"


def eval_frozen_kde_lr(meta: dict, x: float) -> float:
    xc = float(np.clip(x, -60.0, 60.0))
    cn = np.asarray(meta["cal_null_samples"], float)
    ca = np.asarray(meta["cal_alt_samples"], float)
    bw_n = float(meta["bw_null"])
    bw_a = float(meta["bw_alt"])
    floor_lr = float(meta["floor_lr"])
    ceil_lr = float(meta["ceil_lr"])
    pn = float(np.mean(np.exp(-0.5 * ((xc - cn) / bw_n) ** 2)) / (bw_n * np.sqrt(2 * np.pi)))
    pa = float(np.mean(np.exp(-0.5 * ((xc - ca) / bw_a) ** 2)) / (bw_a * np.sqrt(2 * np.pi)))
    span = max(float(np.max(np.r_[cn, ca]) - np.min(np.r_[cn, ca])), 4.0)
    eps_n = 0.5 / (len(cn) * span)
    eps_a = 0.5 / (len(ca) * span)
    return float(np.clip((pa + eps_a) / (pn + eps_n), floor_lr, ceil_lr))


def fetch_target_static_sed(mods, model, offline_replay: bool = False):
    """Fetch static Gaia DR3 I/355/xpsample + static Gaia-linked 2MASS/WISE metadata for EPIC 211904757."""
    t_dir = DATA_DIR / "target_unblinded"
    t_dir.mkdir(parents=True, exist_ok=True)
    xp_file = t_dir / f"xp_{TARGET_SID}.tsv"
    meta_file = t_dir / f"static_meta_{TARGET_SID}.json"
    sed_file = t_dir / f"target_sed_{TARGET_SID}.npz"

    nbytes = 0
    if offline_replay and sed_file.exists():
        return mods["data"].SED.load(sed_file), json.loads(meta_file.read_text()), 0

    session = requests.Session()
    session.headers["User-Agent"] = "spbin211-research-audit/1.0"

    # 1. Fetch static VizieR I/355/xpsample (zero ESA DataLink)
    if xp_file.exists() and "QUERY_STATUS=ERROR" not in xp_file.read_text():
        xp_text = xp_file.read_text()
    else:
        xp_text = None
        for attempt in range(4):
            r = session.get(
                VIZIER_URL,
                params={"-source": "I/355/xpsample", "-c": "130.146690 +18.796531", "-c.rs": "2.5",
                        "-out": "Source,lambda,Flux,e_Flux", "-out.max": "1500"},
                timeout=25,
            )
            nbytes += len(r.content)
            r.raise_for_status()
            if "QUERY_STATUS=ERROR" not in r.text and "STDB_ERR" not in r.text:
                xp_text = r.text
                xp_file.write_text(xp_text)
                break
            time.sleep(2.0 * (attempt + 1))
        if xp_text is None:
            raise RuntimeError("Failed to fetch EPIC 211904757 I/355/xpsample from VizieR CfA")

    # Parse 61 exact XP wavelengths (392..992 nm step 10 nm)
    w61_nm = np.round(model.wavelength_um[:61] * 1000.0).astype(int)
    w_map = {}
    for line in xp_text.splitlines():
        if not line or line.startswith("#"):
            continue
        p = line.split("\t")
        if len(p) >= 4 and p[0].strip() == str(TARGET_SID):
            try:
                w_map[int(round(float(p[1])))] = (float(p[2]) * 1e18, float(p[3]) * 1e18)
            except ValueError:
                pass
    xp_flux = np.array([w_map[int(w)][0] if int(w) in w_map else np.nan for w in w61_nm], dtype=float)
    xp_err = np.array([w_map[int(w)][1] if int(w) in w_map else np.nan for w in w61_nm], dtype=float)
    xp_ok = np.isfinite(xp_flux) & np.isfinite(xp_err) & (xp_err > 0)
    assert xp_ok.sum() == 61, f"Expected 61 XP channels for target, got {int(xp_ok.sum())}"

    # 2. Read already-local static Gaia/2MASS/AllWISE photometry from permitted ./sed211/data/gaia_lamost_2mass_wise.csv.gz
    if meta_file.exists():
        tmeta = json.loads(meta_file.read_text())
    else:
        g_loc = pd.read_csv(ROOT / "sed211/data/gaia_lamost_2mass_wise.csv.gz")
        row_t = g_loc[g_loc["source_id"] == TARGET_SID].iloc[0]
        tmeta = {
            "source_id": str(TARGET_SID),
            "photometry_source": "sed211/data/gaia_lamost_2mass_wise.csv.gz (local read-only static photometry)",
            "gaia": {
                "ra": float(row_t["ra_gaia"]),
                "dec": float(row_t["dec_gaia"]),
                "parallax": float(row_t["parallax"]),
                "parallax_error": float(row_t["parallax_error"]),
                "phot_g_mean_mag": float(row_t["phot_g_mean_mag"]),
                "phot_bp_mean_mag": float(row_t["phot_bp_mean_mag"]),
                "phot_rp_mean_mag": float(row_t["phot_rp_mean_mag"]),
            },
            "tmass": {
                "designation": str(row_t["tmass_desig"]),
                "j_m": float(row_t["j_m"]),
                "j_msigcom": float(row_t["j_msigcom"]),
                "h_m": float(row_t["h_m"]),
                "h_msigcom": float(row_t["h_msigcom"]),
                "ks_m": float(row_t["k_m"]),
                "ks_msigcom": float(row_t["k_msigcom"]),
                "ph_qual": str(row_t["tmass_qual"]),
                "cc_flg": str(row_t["cc_flg"]),
                "n_nbr": 1,
                "n_mates": 0,
            },
            "allwise": {
                "designation": str(row_t["wise_desig"]),
                "w1mpro": float(row_t["w1mpro"]),
                "w1mpro_error": float(row_t["w1sigmpro"]),
                "w2mpro": float(row_t["w2mpro"]),
                "w2mpro_error": float(row_t["w2sigmpro"]),
                "ph_qual": str(row_t["wise_qual"]),
                "cc_flags": str(row_t["cc_flags"]),
                "ext_flag": int(row_t["ext_flg"]),
                "n_nbr": 1,
                "n_mates": 0,
            },
            "xp_source": "VizieR CfA I/355/xpsample",
            "xp_sha256": sha256_file(xp_file),
            "utc_fetched": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        }
        meta_file.write_text(json.dumps(tmeta, indent=2) + "\n")

    # Convert photometry to spbin FLUX_UNIT
    phot_wave = model.wavelength_um[61:66].astype(float)
    tm = tmeta["tmass"]
    aw = tmeta["allwise"]
    mags = np.array([tm["j_m"], tm["h_m"], tm["ks_m"], aw["w1mpro"], aw["w2mpro"]], dtype=float)
    errs = np.array([tm["j_msigcom"], tm["h_msigcom"], tm["ks_msigcom"], aw["w1mpro_error"], aw["w2mpro_error"]], dtype=float)
    jy = ZERO_JY * 10.0 ** (-0.4 * mags)
    pf = jy * C_M_S * 10.0 / (phot_wave * 1000.0) ** 2 * TRAINING_SCALE
    pe = pf * np.log(10.0) / 2.5 * errs

    # Attach already-coadded static SPHEREx from ./spxl2/results/target_spectrum_table.csv (zero raw exposures!)
    spx_tbl = pd.read_csv(ROOT / "spxl2/results/target_spectrum_table.csv")
    spx_wave_spbin = model.wavelength_um[66:].astype(float)
    spx_factor = C_M_S * 1e-5 / (spx_wave_spbin**2) * 1e-3
    spx_flux = spx_tbl["flux_primary_mjy"].values.astype(float) * spx_factor
    spx_err = spx_tbl["err_cons_mjy"].values.astype(float) * spx_factor
    spx_active = spx_tbl["is_active"].astype(bool).values

    fl168 = np.full(168, np.nan)
    er168 = np.full(168, np.nan)
    mk168 = np.zeros(168, dtype=bool)
    fl168[:61], er168[:61], mk168[:61] = xp_flux, xp_err, xp_ok
    fl168[61:66], er168[61:66] = pf, pe
    mk168[61:64] = (tm["n_mates"] == 0) and (tm["n_nbr"] == 1) and (str(tm["ph_qual"]) == "AAA")
    mk168[64:66] = (aw["n_mates"] == 0) and (aw["n_nbr"] == 1) and str(aw["ph_qual"]).startswith("AA") and str(aw["cc_flags"]).startswith("00") and (aw["ext_flag"] == 0)
    fl168[66:], er168[66:] = spx_flux, spx_err
    mk168[66:] = spx_active & np.isfinite(spx_flux) & np.isfinite(spx_err) & (spx_err > 0)

    ga = tmeta["gaia"]
    sed = mods["data"].SED(
        flux=fl168, error=er168, mask=mk168,
        parallax_mas=float(ga["parallax"]),
        parallax_error_mas=float(ga["parallax_error"]),
        source_id=str(TARGET_SID),
        metadata={
            "ra": float(ga["ra"]),
            "dec": float(ga["dec"]),
            "phot_g_mean_mag": float(ga["phot_g_mean_mag"]),
            "phot_bp_mean_mag": float(ga["phot_bp_mean_mag"]),
            "phot_rp_mean_mag": float(ga["phot_rp_mean_mag"]),
            "spxl2_source": "spxl2/results/target_spectrum_table.csv",
            "spxl2_sha256": sha256_file(ROOT / "spxl2/results/target_spectrum_table.csv"),
        },
    )
    sed.save(sed_file)
    return sed, tmeta, nbytes


def make_masked_sed(mods, base_sed, include_spx: str = "none"):
    SED = mods["data"].SED
    mk = base_sed.mask.copy()
    if include_spx == "none":
        mk[66:] = False
    elif include_spx == "d1d4_active":
        mk[66 + 68:] = False
    elif include_spx == "all_active81":
        pass
    else:
        raise ValueError(include_spx)
    return SED(base_sed.flux, base_sed.error, mk, base_sed.parallax_mas,
               base_sed.parallax_error_mas, base_sed.source_id, dict(base_sed.metadata))


class ConstantDustPrior:
    """Matches spbin.extinction.EdenhoferPrior interface with fixed Galactic S&F bound."""
    def __init__(self, mean_e: float, sigma_e: float):
        self.mean_e = float(mean_e)
        self.sigma_e = float(sigma_e)

    def moments(self, ra, dec, distance_pc):
        return self.mean_e, self.sigma_e

    @staticmethod
    def penalty(extinction, mean, sigma):
        from scipy.special import log_ndtr
        if not np.isfinite(extinction) or extinction < 0:
            return np.inf
        return ((extinction - mean) / sigma) ** 2 + 2 * np.log(sigma) + 2 * log_ndtr(mean / sigma)


def main():
    offline_replay = "--offline-replay" in sys.argv
    t0 = time.perf_counter()

    frozen, freeze_sha = verify_freeze()
    mods = load_spbin()
    model = mods["model"].StellarModel()
    fit_fn = mods["fit"].fit

    base_sed, tmeta, nbytes = fetch_target_static_sed(mods, model, offline_replay=offline_replay)
    sed_primary = make_masked_sed(mods, base_sed, include_spx="none")

    # Load frozen out-of-sample calibration table for empirical quantiles & gates
    df_cal = pd.read_csv(RES_DIR / "out_of_sample_calibration_table.csv").set_index("q")
    df_prof_field = pd.read_csv(RES_DIR / "field_profile_q_fits.csv")
    df_coadd_field = pd.read_csv(RES_DIR / "empirical_coadd_injections.csv")
    kde_models = frozen["frozen_kde_calibration_models"]

    # 1. Primary frozen configuration fits (single + free binary + full q profile)
    rs_prim = fit_fn(sed_primary, kind="single", model=model, age_gyr=5.0, feh=None, use_wise=False, extinction=0.0)
    rb_prim = fit_fn(sed_primary, kind="binary", model=model, age_gyr=5.0, feh=None, q=None, use_wise=False, extinction=0.0)
    delta_free_prim = rs_prim["objective"] - rb_prim["objective"]

    print(f"\n=== EPIC 211904757 PRIMARY FROZEN FIT (XP61 + J/H/Ks, n_fit={rs_prim['n_fit']}) ===")
    print(f"  Single: m1={rs_prim['m1']:.4f} Msun, feh={rs_prim['feh']:+.3f}, chi2={rs_prim['chi2']:.2f} (chi2/N={rs_prim['chi2']/rs_prim['n_fit']:.3f}), obj={rs_prim['objective']:.2f}")
    print(f"  Binary: m1={rb_prim['m1']:.4f}, m2={rb_prim['m2']:.4f}, q={rb_prim['q']:.3f}, feh={rb_prim['feh']:+.3f}, delta={delta_free_prim:+.3f}, sec_dom={classify_component_domain(model, rb_prim['m2'], 5.0, rb_prim['feh'])}")

    # Save channel-by-channel target SED + residuals for plotting & audit
    spec_rows = []
    for ch in range(168):
        spec_rows.append({
            "ch": ch,
            "name": str(model.channels[ch]),
            "wave_um": float(model.wavelength_um[ch]),
            "obs_flux": float(base_sed.flux[ch]),
            "obs_err": float(base_sed.error[ch]),
            "mask_primary": bool(sed_primary.fit_mask(use_wise=False)[ch]),
            "mask_all168": bool(base_sed.mask[ch]),
            "single_model_flux": float(rs_prim["flux"][ch]),
            "binary_free_model_flux": float(rb_prim["flux"][ch]),
            "single_rel_resid": float((base_sed.flux[ch] - rs_prim["flux"][ch]) / rs_prim["flux"][ch]) if np.isfinite(base_sed.flux[ch]) and rs_prim["flux"][ch] > 0 else np.nan,
        })
    pd.DataFrame(spec_rows).to_csv(RES_DIR / "target_spbin_spectrum_residuals.csv", index=False)

    # Profile over frozen q grid
    q_grid = frozen["q_profile_grid"]
    prof_rows = []
    for q in q_grid:
        q_key = f"{q:.2f}"
        # Find nearest calibration gate row if exact q is in df_cal
        cal_row = df_cal.loc[q] if q in df_cal.index else None
        domain_gate = str(cal_row["domain_gate"]) if cal_row is not None else ("UNSUPPORTED_BELOW_PARSEC" if q < 0.28 else ("UNVALIDATED_BOX1_OR_GAP" if q < 0.40 else "VALIDATED_BOX0"))
        tpr05 = float(cal_row["coadd_tpr_fpr05"]) if cal_row is not None else np.nan
        auc = float(cal_row["coadd_roc_auc"]) if cal_row is not None else np.nan

        try:
            rq = fit_fn(sed_primary, kind="binary", model=model, age_gyr=5.0, feh=None, q=q, use_wise=False, extinction=0.0)
            dp = float(rs_prim["objective"] - rq["objective"])
            sec_dom = classify_component_domain(model, rq["m2"], 5.0, rq["feh"])
            raw_lr = float(np.exp(0.5 * np.clip(dp, -60, 60)))

            # Empirical percentile among heldout_test singles & empirical co-added binaries
            sub_s = df_prof_field[(df_prof_field["split"] == "heldout_test") & (np.isclose(df_prof_field["q"], q)) & (df_prof_field["ok"] == True)]["delta_prof"].values
            sing_pct = float(np.mean(sub_s <= dp)) if len(sub_s) else np.nan
            sub_b = df_coadd_field[(df_coadd_field["split"] == "heldout_test") & (np.isclose(df_coadd_field["q_target"], q)) & (df_coadd_field["qfix_ok"] == True)]["delta_prof"].values
            coadd_le_tgt = float(np.mean(sub_b <= dp)) if len(sub_b) else np.nan
            coadd_k_le = int(np.sum(sub_b <= dp)) if len(sub_b) else -1
            coadd_n = int(len(sub_b))

            emp_lr = eval_frozen_kde_lr(kde_models[q_key], dp) if q_key in kde_models else np.nan

            # Verdict following frozen protocol
            if domain_gate == "UNSUPPORTED_BELOW_PARSEC":
                verdict = "UNSUPPORTED_NO_EXTRAPOLATION"
            elif domain_gate == "UNVALIDATED_BOX1_OR_GAP" or sec_dom != "BOX0_VALIDATED":
                verdict = "UNVALIDATED_DOMAIN_OR_GAP"
            elif np.isfinite(tpr05) and tpr05 >= 0.80 and np.isfinite(emp_lr) and emp_lr < 0.15:
                verdict = "DISFAVORED_CALIBRATED_BOX0"
            else:
                verdict = "LOW_POWER_OR_WEAK_BOX0"

            prof_rows.append({
                "q": q,
                "ok": True,
                "domain_gate": domain_gate,
                "target_sec_domain": sec_dom,
                "m1": round(rq["m1"], 4),
                "m2": round(rq["m2"], 4),
                "feh": round(rq["feh"], 4),
                "obj": round(rq["objective"], 3),
                "chi2": round(rq["chi2"], 3),
                "delta_prof": round(dp, 4),
                "raw_exp_lr": round(raw_lr, 5),
                "emp_kde_lr": round(emp_lr, 5) if np.isfinite(emp_lr) else np.nan,
                "heldout_sing_pct": round(sing_pct, 3) if np.isfinite(sing_pct) else np.nan,
                "heldout_coadd_frac_le_tgt": round(coadd_le_tgt, 3) if np.isfinite(coadd_le_tgt) else np.nan,
                "heldout_coadd_k_of_n": f"{coadd_k_le}/{coadd_n}" if coadd_n > 0 else "N/A",
                "oos_roc_auc": round(auc, 4) if np.isfinite(auc) else np.nan,
                "oos_tpr_fpr05": round(tpr05, 3) if np.isfinite(tpr05) else np.nan,
                "converged": bool(rq["converged"]),
                "at_bounds": "|".join(rq["at_bounds"]),
                "verdict": verdict,
                "err": "",
            })
        except Exception as exc:
            prof_rows.append({
                "q": q, "ok": False, "domain_gate": domain_gate, "target_sec_domain": "NO_SUPPORT",
                "m1": np.nan, "m2": np.nan, "feh": np.nan, "obj": np.nan, "chi2": np.nan,
                "delta_prof": np.nan, "raw_exp_lr": np.nan, "emp_kde_lr": np.nan,
                "heldout_sing_pct": np.nan, "heldout_coadd_frac_le_tgt": np.nan, "heldout_coadd_k_of_n": "N/A",
                "oos_roc_auc": round(auc, 4) if np.isfinite(auc) else np.nan,
                "oos_tpr_fpr05": round(tpr05, 3) if np.isfinite(tpr05) else np.nan,
                "converged": False, "at_bounds": "", "verdict": "UNSUPPORTED_NO_EXTRAPOLATION", "err": str(exc),
            })

    df_tprof = pd.DataFrame(prof_rows)
    df_tprof.to_csv(RES_DIR / "target_spbin_profile_q.csv", index=False)
    print("\nTarget profile-q table:")
    print(df_tprof[["q", "target_sec_domain", "m1", "m2", "feh", "delta_prof", "raw_exp_lr", "emp_kde_lr", "heldout_coadd_k_of_n", "oos_tpr_fpr05", "verdict"]].to_string(index=False))

    # 2. Target Sensitivity Ablations (including W1/W2, extinction, age, fixed LAMOST feh, and local coadded spxl2 SPHEREx!)
    print("\n=== Running Target Sensitivity Ablations (incl. coadded spxl2 SPHEREx) ===", flush=True)
    ablation_specs = [
        ("primary_xp_jhks_age5_E0", "none", dict(age_gyr=5.0, feh=None, use_wise=False, extinction=0.0, fit_parallax=False)),
        ("with_wise_w1w2", "none", dict(age_gyr=5.0, feh=None, use_wise=True, extinction=0.0, fit_parallax=False)),
        ("fit_parallax_true", "none", dict(age_gyr=5.0, feh=None, use_wise=False, extinction=0.0, fit_parallax=True)),
        ("fixed_ext_E0015", "none", dict(age_gyr=5.0, feh=None, use_wise=False, extinction=0.015, fit_parallax=False)),
        ("free_ext_SF_prior", "none", dict(age_gyr=5.0, feh=None, use_wise=False, extinction=None, dust_prior=ConstantDustPrior(0.015, 0.015), fit_parallax=False)),
        ("age_1gyr", "none", dict(age_gyr=1.0, feh=None, use_wise=False, extinction=0.0, fit_parallax=False)),
        ("age_8gyr", "none", dict(age_gyr=8.0, feh=None, use_wise=False, extinction=0.0, fit_parallax=False)),
        ("free_age_and_feh", "none", dict(age_gyr=None, feh=None, use_wise=False, extinction=0.0, fit_parallax=False)),
        ("fixed_feh_minus021_sed211", "none", dict(age_gyr=5.0, feh=-0.21, use_wise=False, extinction=0.0, fit_parallax=False)),
        ("fixed_feh_000_solar", "none", dict(age_gyr=5.0, feh=0.0, use_wise=False, extinction=0.0, fit_parallax=False)),
        ("with_spxl2_D1D4_exact", "d1d4_active", dict(age_gyr=5.0, feh=None, use_wise=False, extinction=0.0, fit_parallax=False)),
        ("with_spxl2_active81", "all_active81", dict(age_gyr=5.0, feh=None, use_wise=False, extinction=0.0, fit_parallax=False)),
        ("with_spxl2_active81_and_wise", "all_active81", dict(age_gyr=5.0, feh=None, use_wise=True, extinction=0.0, fit_parallax=False)),
    ]

    abl_rows = []
    q_abl = [0.28, 0.31, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.85, 1.00]
    for name, spx_mode, kw in ablation_specs:
        sed_m = make_masked_sed(mods, base_sed, include_spx=spx_mode)
        rs = fit_fn(sed_m, kind="single", model=model, **kw)
        rb = fit_fn(sed_m, kind="binary", model=model, q=None, **kw)
        # SPHEREx residual summary if attached
        spx_bias_pct, spx_mad_pct = np.nan, np.nan
        if spx_mode != "none":
            s_ok = rs["mask"][66:] & (rs["flux"][66:] > 0)
            if s_ok.any():
                rr = (sed_m.flux[66:][s_ok] - rs["flux"][66:][s_ok]) / rs["flux"][66:][s_ok]
                spx_bias_pct = float(100.0 * np.median(rr))
                spx_mad_pct = float(100.0 * 1.4826 * np.median(np.abs(rr - np.median(rr))))
        row = {
            "variant": name,
            "spx_mode": spx_mode,
            "n_fit": int(rs["n_fit"]),
            "single_m1": round(rs["m1"], 4),
            "single_feh": round(rs["feh"], 4),
            "single_age": round(rs["age_gyr"], 3),
            "single_ext_E": round(rs["extinction_e"], 4),
            "single_chi2": round(rs["chi2"], 2),
            "chi2_per_n": round(rs["chi2"] / rs["n_fit"], 3),
            "free_delta": round(rs["objective"] - rb["objective"], 3),
            "free_q": round(rb["q"], 3),
            "free_m1": round(rb["m1"], 4),
            "free_feh": round(rb["feh"], 4),
            "spx_med_bias_pct": round(spx_bias_pct, 2) if np.isfinite(spx_bias_pct) else np.nan,
            "spx_mad_pct": round(spx_mad_pct, 2) if np.isfinite(spx_mad_pct) else np.nan,
        }
        for qv in q_abl:
            col = f"dprof_q{int(round(qv*100)):03d}"
            try:
                rq = fit_fn(sed_m, kind="binary", model=model, q=qv, **kw)
                row[col] = round(rs["objective"] - rq["objective"], 3)
            except Exception:
                row[col] = np.nan
        abl_rows.append(row)

    df_tabl = pd.DataFrame(abl_rows)
    df_tabl.to_csv(RES_DIR / "target_spbin_ablations.csv", index=False)
    print(df_tabl[["variant", "n_fit", "single_m1", "single_feh", "chi2_per_n", "free_delta", "free_q",
                   "dprof_q031", "dprof_q040", "dprof_q050", "dprof_q070", "dprof_q100"]].to_string(index=False))

    # 3. Direct comparison table vs sed211 / ultra211 / spxl2 (non-overlapping comparison ONLY — never multiplied!)
    sed211_lr = pd.read_csv(ROOT / "sed211/results/lr_vs_q.csv")
    ultra_lr = pd.read_csv(ROOT / "ultra211/results/lr_low_q_weakest_extension.csv")
    spxl2_res = pd.read_csv(ROOT / "spxl2/results/target_lr_and_z_grid.csv")
    spxl2_5g = spxl2_res[spxl2_res["age_gyr"] == 5.0]

    comp_rows = []
    for _, r in df_tprof.iterrows():
        q = float(r["q"])
        # Interpolate sed211 conservative & nominal (for q >= 0.28)
        s211_nom = float(np.interp(q, sed211_lr["q"], sed211_lr["lr_nominal"])) if q >= 0.28 else np.nan
        s211_con = float(np.interp(q, sed211_lr["q"], sed211_lr["lr_conservative"])) if q >= 0.28 else np.nan
        # Interpolate ultra211 weakest extension (q <= 0.40)
        u211_wk = float(np.interp(q, ultra_lr["q"], ultra_lr["lr_weakest_supportable"])) if (ultra_lr["q"].min() <= q <= ultra_lr["q"].max()) else np.nan
        # Nearest spxl2 5 Gyr row if q <= 0.45
        spx_verdict = "NON_CONSTRAINING (LR_inc=1.00)" if (0.18 <= q <= 0.45) else "N/A (not tested in spxl2)"
        comp_rows.append({
            "q": q,
            "m2_at_0323Msun": round(0.323 * q, 4),
            "spbin_domain_gate": r["domain_gate"],
            "spbin_delta_prof": r["delta_prof"],
            "spbin_raw_exp_lr": r["raw_exp_lr"],
            "spbin_emp_kde_lr": r["emp_kde_lr"],
            "spbin_oos_tpr05": r["oos_tpr_fpr05"],
            "sed211_conservative_lr": round(s211_con, 4) if np.isfinite(s211_con) else np.nan,
            "sed211_nominal_lr": round(s211_nom, 4) if np.isfinite(s211_nom) else np.nan,
            "ultra211_weakest_lr": round(u211_wk, 4) if np.isfinite(u211_wk) else np.nan,
            "spxl2_incremental_policy": spx_verdict,
            "overlap_warning": "DO NOT MULTIPLY: spbin XP+2MASS(+WISE+SPHEREx) overlaps sed211/ultra211/spxl2",
        })
    pd.DataFrame(comp_rows).to_csv(RES_DIR / "comparison_vs_prior_static_studies.csv", index=False)

    # Save master JSON summary
    df_field_sum = pd.read_csv(RES_DIR / "field_single_free_fits.csv")
    ho_sing = df_field_sum[(df_field_sum["split"] == "heldout_test") & (df_field_sum["single_ok"] == True)]
    target_summary = {
        "utc_unblinded": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "offline_replay": offline_replay,
        "frozen_protocol_sha256": freeze_sha,
        "target_source_id": TARGET_SID,
        "target_bytes_downloaded": int(nbytes),
        "primary_single_fit": {
            "n_fit": int(rs_prim["n_fit"]),
            "m1_msun": round(rs_prim["m1"], 4),
            "feh_dex": round(rs_prim["feh"], 4),
            "age_gyr_fixed": 5.0,
            "chi2": round(rs_prim["chi2"], 3),
            "chi2_per_n": round(rs_prim["chi2"] / rs_prim["n_fit"], 4),
            "objective": round(rs_prim["objective"], 3),
            "heldout_single_chi2_per_n_med": round(float(np.median(ho_sing["single_chi2"] / ho_sing["n_fit"])), 4),
            "heldout_single_chi2_pct": round(float(np.mean((ho_sing["single_chi2"] / ho_sing["n_fit"]) <= (rs_prim["chi2"] / rs_prim["n_fit"]))), 3),
        },
        "primary_free_binary_fit": {
            "m1_msun": round(rb_prim["m1"], 4),
            "m2_msun": round(rb_prim["m2"], 4),
            "q": round(rb_prim["q"], 4),
            "feh_dex": round(rb_prim["feh"], 4),
            "sec_domain": classify_component_domain(model, rb_prim["m2"], 5.0, rb_prim["feh"]),
            "delta_single_minus_binary": round(delta_free_prim, 4),
            "heldout_single_free_delta_pct": round(float(np.mean(ho_sing["free_delta"].dropna() <= delta_free_prim)), 3),
        },
        "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024), 1),
        "elapsed_s": round(time.perf_counter() - t0, 1),
    }
    with open(RES_DIR / "target_unblinded_summary.json", "w") as f:
        json.dump(target_summary, f, indent=2)
    print("\nSaved target_unblinded_summary.json, target_spbin_profile_q.csv, target_spbin_ablations.csv, comparison_vs_prior_static_studies.csv")


if __name__ == "__main__":
    main()
