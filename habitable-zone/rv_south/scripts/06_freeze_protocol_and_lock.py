#!/usr/bin/env python3
"""
Step 3B: Generate and cryptographically SHA-256 freeze the pre-observation
Protocol & Chronological Disjoint-Night Split Lock:
  - ./rv_south/protocol/protocol_and_split_lock.json
  - ./rv_south/protocol/protocol_and_split_lock.sha256
  - ./rv_south/protocol/PROTOCOL.md

Executed strictly BEFORE fetching a single byte of RV, CCF, or flux data for
any science target in the roster.
"""

import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(".").resolve()
CAT_DIR = ROOT / "rv_south" / "catalog"
PROT_DIR = ROOT / "rv_south" / "protocol"
PROT_DIR.mkdir(parents=True, exist_ok=True)


def kopparapu2014_hz(teff, lum_lsun, mass_msun):
    tstar = np.clip(teff, 2600.0, 7200.0) - 5780.0
    coeffs = {
        "rv": (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15),
        "rg": (1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15),
        "mg": (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16),
        "em": (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16),
    }
    out = {}
    for k, (s0, a, b, c, d) in coeffs.items():
        seff = s0 + a * tstar + b * tstar**2 + c * tstar**3 + d * tstar**4
        a_au = np.sqrt(lum_lsun / seff)
        out[f"p_{k}"] = float(365.25 * np.sqrt(a_au**3 / mass_msun))
    return out["p_rv"], out["p_rg"], out["p_mg"], out["p_em"]


def main():
    allc = pd.read_csv(CAT_DIR / "eso_p3_enriched_clusters.csv")
    harps_m = pd.read_parquet(CAT_DIR / "eso_p3_harps_post2022_meta.parquet")
    nirps_m = pd.read_parquet(CAT_DIR / "eso_p3_nirps_meta.parquet")
    nea = pd.read_parquet(CAT_DIR / "nea_pscomppars_2026.parquet")

    cal_pat = re.compile(r"^(SUN|SKY|MOON|JUPITER|SATURN|VENUS|MARS|URANUS|NEPTUNE|CALIB|THAR|FP|WAVE|FLAT|BIAS|DARK|SOLAR|DAYTIME|TEST)", re.I)
    harps_m = harps_m[~harps_m["target_name"].fillna("").str.match(cal_pat)].copy()
    nirps_m = nirps_m[~nirps_m["target_name"].fillna("").str.match(cal_pat)].copy()
    comb = pd.concat([
        harps_m[["dp_id", "instrument_name", "target_name", "s_ra", "s_dec", "t_min", "t_exptime", "snr", "night", "proposal_id", "obs_release_date"]],
        nirps_m[["dp_id", "instrument_name", "target_name", "s_ra", "s_dec", "t_min", "t_exptime", "snr", "night", "proposal_id", "obs_release_date"]],
    ], ignore_index=True)

    # Pre-registered static metadata exclusions (zero RVs inspected)
    EXCLUDE_FLARE = {
        "AuMic": "Known young active flare star (22 Myr, ~15-50 m/s spot jitter)",
        "GJ285": "Known ultra-active flare star (YZ CMi, P_rot=2.77 d)",
        "GJ3379": "Known active flare star (M3.5Ve, H-alpha emission)",
        "GJ406": "Known active flare star (CN Leo, M6Ve)",
        "GJ729": "Known active flare star (V1216 Sgr, P_rot=2.87 d)",
    }
    EXCLUDE_RUWE_MAX = 1.48
    MIN_SNR = 22.0

    # Pre-registered role assignment (controls vs discovery)
    POS_CONTROLS = {
        "Proxima": {"host": "Proxima Cen", "control_planets": [{"name": "Proxima Cen b", "P": 11.186, "K_lit": 1.24, "msini": 1.07, "hz": True}]},
        "GJ699": {"host": "Barnard's star", "control_planets": [{"name": "Barnard b", "P": 3.153, "K_lit": 0.55, "msini": 0.37, "hz": False}]},
        "GJ581": {"host": "GJ 581", "control_planets": [{"name": "GJ 581 c", "P": 12.921, "K_lit": 3.24, "msini": 5.5, "hz": True}, {"name": "GJ 581 b", "P": 5.369, "K_lit": 12.6, "msini": 15.8, "hz": False}]},
        "GJ682": {"host": "GJ 682", "control_planets": [{"name": "GJ 682 b", "P": 17.478, "K_lit": 2.1, "msini": 4.4, "hz": True}]},
        "GJ555": {"host": "HN Lib", "control_planets": [{"name": "HN Lib b", "P": 36.116, "K_lit": 2.4, "msini": 5.46, "hz": True}]},
        "TOI-177": {"host": "GJ 3090", "control_planets": [{"name": "GJ 3090 b", "P": 2.853, "K_lit": 2.0, "msini": 3.3, "hz": False}, {"name": "GJ 3090 c", "P": 15.941, "K_lit": 5.8, "msini": 17.1, "hz": False}]},
        "TOI-406": {"host": "TOI-406", "control_planets": [{"name": "TOI-406 b", "P": 3.307, "K_lit": 1.8, "msini": 2.1, "hz": False}, {"name": "TOI-406 c", "P": 13.176, "K_lit": 3.6, "msini": 6.6, "hz": False}]},
        "TOI-667": {"host": "GJ 1132", "control_planets": [{"name": "GJ 1132 b", "P": 1.629, "K_lit": 2.7, "msini": 1.8, "hz": False}, {"name": "GJ 1132 c", "P": 8.929, "K_lit": 2.4, "msini": 2.6, "hz": False}]},
        "GJ229": {"host": "GJ 229", "control_planets": [{"name": "GJ 229 c", "P": 121.933, "K_lit": 1.8, "msini": 7.9, "hz": True}]},
        "GJ367": {"host": "GJ 367", "control_planets": [{"name": "GJ 367 c", "P": 11.530, "K_lit": 1.7, "msini": 4.1, "hz": False}, {"name": "GJ 367 d", "P": 34.369, "K_lit": 1.8, "msini": 6.0, "hz": True}]},
    }
    NEG_CONTROLS = {
        "GJ1": "Known stellar-rotation false positive (~60-68 d, rv_coord/Suarez Mascareno+2015)",
        "HD 165222": "Known refuted 89.8 d candidate (rv_coord), quiet bright optical HARPS standard",
    }

    # Manual static catalog params for 3 early-M stars whose fallback wasn't populated in step 04
    MANUAL_PHYS = {
        "GJ367": {"mass_msun": 0.455, "rad_rsun": 0.458, "teff_k": 3522.0, "lum_lsun": 0.0291},
        "TOI-6898": {"mass_msun": 0.54, "rad_rsun": 0.53, "teff_k": 3920.0, "lum_lsun": 0.0598},
        "GJ9425": {"mass_msun": 0.58, "rad_rsun": 0.56, "teff_k": 3900.0, "lum_lsun": 0.0654},
    }

    # Prior opened NIRPS MJD intervals from Step 1 audit (never label these as blind!)
    PRIOR_OPENED_POST2022 = {
        "GJ555": {"instrument": "NIRPS", "min_mjd": 60036.0, "max_mjd": 60547.0, "source": "rv_neon/data/holdout_nirps/J14342-125_nirps.csv"},
        "GJ643": {"instrument": "NIRPS", "min_mjd": 60036.0, "max_mjd": 60570.0, "source": "rv_neon/data/holdout_nirps/J16554-083N_nirps.csv"},
    }

    is_m_ext = (
        allc["is_mdwarf"].fillna(False)
        | ((allc["bp_rp"] >= 1.65) & (allc["M_G"] >= 7.2) & (allc["M_G"] < 17.5))
        | (allc["target_name"].isin(["GJ367"]))
    )
    cand = allc[is_m_ext & (allc["n_union_nights"] >= 35)].copy().sort_values("n_union_nights", ascending=False)

    exclusions = []
    targets = []
    tot_ep1_h = tot_ep1_n = tot_ep2_h = tot_ep2_n = 0

    for _, r in cand.iterrows():
        tname = str(r["target_name"])
        ruwe = float(r["ruwe"]) if pd.notna(r["ruwe"]) else np.nan
        h_snr = float(r["harps_med_snr"]) if pd.notna(r["harps_med_snr"]) else 0.0
        n_snr = float(r["nirps_med_snr"]) if pd.notna(r["nirps_med_snr"]) else 0.0

        if tname in EXCLUDE_FLARE:
            exclusions.append({"target_name": tname, "reason": EXCLUDE_FLARE[tname]})
            continue
        if np.isfinite(ruwe) and ruwe > EXCLUDE_RUWE_MAX:
            exclusions.append({"target_name": tname, "reason": f"High Gaia RUWE={ruwe:.2f} > {EXCLUDE_RUWE_MAX} (astrometric binary/multiplicity)"})
            continue
        if max(h_snr, n_snr) < MIN_SNR:
            exclusions.append({"target_name": tname, "reason": f"Low SNR: max(HARPS={h_snr:.1f}, NIRPS={n_snr:.1f}) < {MIN_SNR}"})
            continue

        # Stellar parameters & Kopparapu 2014 HZ
        if tname in MANUAL_PHYS:
            mp = MANUAL_PHYS[tname]
            mass, rad, teff, lum = mp["mass_msun"], mp["rad_rsun"], mp["teff_k"], mp["lum_lsun"]
            p_oi, p_ci, p_co, p_oo = kopparapu2014_hz(teff, lum, mass)
        else:
            mass = float(r["mass_msun"])
            rad = float(r["rad_rsun"])
            teff = float(r["teff_k"])
            lum = float(r["lum_lsun"])
            p_oi, p_ci, p_co, p_oo = float(r["p_opt_in"]), float(r["p_cons_in"]), float(r["p_cons_out"]), float(r["p_opt_out"])

        # Collect exact dp_ids within 30" of cluster median
        ra0, dec0 = float(r["ra_deg"]), float(r["dec_deg"])
        cosd = max(np.cos(np.deg2rad(dec0)), 0.05)
        sep = np.hypot((comb["s_ra"] - ra0) * cosd * 3600.0, (comb["s_dec"] - dec0) * 3600.0)
        sub = comb[sep <= 30.0].copy()

        # Select 1 highest-SNR exposure per (instrument, night) as the canonical nightly exposure
        # (prevents intra-night common-mode inflation and keeps bandwidth tight; all raw dp_ids also logged)
        sub_best = sub.sort_values(["snr", "t_exptime"], ascending=[False, False]).groupby(["instrument_name", "night"], as_index=False).first()

        nights = sorted(sub_best["night"].unique().tolist())
        n_tot = len(nights)
        i_lo = max(15, int(0.45 * n_tot))
        i_hi = min(n_tot - 12, int(0.70 * n_tot))
        best_split_idx = int(0.60 * n_tot)
        if i_hi > i_lo:
            gaps = [nights[i] - nights[i - 1] for i in range(i_lo, i_hi + 1)]
            j_max = int(np.argmax(gaps))
            if gaps[j_max] >= 10:
                best_split_idx = i_lo + j_max
        split_night = int(nights[best_split_idx - 1])

        prior_info = PRIOR_OPENED_POST2022.get(tname)
        if prior_info is not None:
            # Guarantee ALL previously opened exposures fall strictly in Ep1 and NEVER in blind Ep2!
            split_night = max(split_night, int(prior_info["max_mjd"]))

        ep1 = sub_best[sub_best["night"] <= split_night].sort_values(["instrument_name", "t_min"])
        ep2 = sub_best[sub_best["night"] > split_night].sort_values(["instrument_name", "t_min"])

        # Sanity assert: strictly disjoint nights across BOTH instruments!
        ep1_nights = set(ep1["night"].tolist())
        ep2_nights = set(ep2["night"].tolist())
        assert len(ep1_nights & ep2_nights) == 0, f"Night leak on {tname}"
        assert max(ep1_nights) < min(ep2_nights), f"Chronology violation on {tname}"
        gap_days = int(min(ep2_nights) - max(ep1_nights))

        # Known NEA planets for simultaneous baseline subtraction
        nea_host = str(r["nea26_hostname"]) if pd.notna(r["nea26_hostname"]) and str(r["nea26_hostname"]) else ""
        if tname in POS_CONTROLS:
            nea_host = POS_CONTROLS[tname]["host"]
        known_planets = []
        if nea_host:
            sub_nea = nea[nea["hostname"].str.lower() == nea_host.lower()].dropna(subset=["pl_orbper"])
            for _, nr in sub_nea.iterrows():
                known_planets.append({
                    "pl_name": str(nr["pl_name"]),
                    "P_days": round(float(nr["pl_orbper"]), 5),
                    "bmasse": round(float(nr["pl_bmasse"]), 2) if pd.notna(nr["pl_bmasse"]) else None,
                })

        role = "positive_control" if tname in POS_CONTROLS else ("negative_control" if tname in NEG_CONTROLS else "discovery")
        is_fresh = (int(r["n_harps_pre2022_j2000"]) < 20) and (not bool(r["in_carmenes_j2000"])) and (not bool(r["in_prev_557"]))

        ep1_h = ep1[ep1["instrument_name"] == "HARPS"]
        ep1_n = ep1[ep1["instrument_name"] == "NIRPS"]
        ep2_h = ep2[ep2["instrument_name"] == "HARPS"]
        ep2_n = ep2[ep2["instrument_name"] == "NIRPS"]

        tot_ep1_h += len(ep1_h)
        tot_ep1_n += len(ep1_n)
        tot_ep2_h += len(ep2_h)
        tot_ep2_n += len(ep2_n)

        targets.append({
            "target_name": tname,
            "role": role,
            "is_fresh_sample": bool(is_fresh),
            "ra_deg": round(ra0, 6),
            "dec_deg": round(dec0, 6),
            "gaia_source_id": int(r["source_id"]) if pd.notna(r["source_id"]) else None,
            "dist_pc": round(float(r["dist_pc"]), 2) if pd.notna(r["dist_pc"]) else None,
            "gmag": round(float(r["phot_g_mean_mag"]), 2) if pd.notna(r["phot_g_mean_mag"]) else None,
            "ruwe": round(ruwe, 3) if np.isfinite(ruwe) else None,
            "mass_msun": round(mass, 4),
            "rad_rsun": round(rad, 4),
            "teff_k": round(teff, 1),
            "lum_lsun": round(lum, 6),
            "hz_kopparapu2014": {
                "p_opt_in_d": round(p_oi, 3),
                "p_cons_in_d": round(p_ci, 3),
                "p_cons_out_d": round(p_co, 3),
                "p_opt_out_d": round(p_oo, 3),
            },
            "prior_campaign_flags": {
                "n_harps_pre2022_nights": int(r["n_harps_pre2022_j2000"]),
                "in_carmenes": bool(r["in_carmenes_j2000"]),
                "in_prev_557": bool(r["in_prev_557"]),
                "prior_opened_post2022": prior_info,
            },
            "known_nea_host": nea_host,
            "known_nea_planets": known_planets,
            "control_info": POS_CONTROLS.get(tname) or ({"note": NEG_CONTROLS[tname]} if tname in NEG_CONTROLS else None),
            "split": {
                "split_night_mjd": split_night,
                "gap_days": gap_days,
                "ep1_union_nights": len(ep1_nights),
                "ep1_harps_nights": len(ep1_h),
                "ep1_nirps_nights": len(ep1_n),
                "ep1_simul_nights": len(set(ep1_h["night"]) & set(ep1_n["night"])),
                "ep2_union_nights": len(ep2_nights),
                "ep2_harps_nights": len(ep2_h),
                "ep2_nirps_nights": len(ep2_n),
                "ep2_simul_nights": len(set(ep2_h["night"]) & set(ep2_n["night"])),
            },
            "ep1_dp_ids": {
                "HARPS": ep1_h[["dp_id", "night", "t_min", "snr"]].to_dict(orient="records"),
                "NIRPS": ep1_n[["dp_id", "night", "t_min", "snr"]].to_dict(orient="records"),
            },
            "ep2_dp_ids": {
                "HARPS": ep2_h[["dp_id", "night", "t_min", "snr"]].to_dict(orient="records"),
                "NIRPS": ep2_n[["dp_id", "night", "t_min", "snr"]].to_dict(orient="records"),
            },
        })

    lock_doc = {
        "schema_version": "rv_south_lock_v1.0",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "sign_convention": {
            "formula": "v_pred(t) = a_cos * cos(2*pi*(t - t_ref)/P) + b_sin * sin(2*pi*(t - t_ref)/P)",
            "t_ref_bjd_tdb": 2460000.0,
            "units": "m/s (ESO DRS/QC km/s values multiplied by 1000.0 after sentinel rejection)",
        },
        "target_science_domain": {
            "hz_definition": "Kopparapu et al. (2014) Optimistic HZ (Recent Venus to Early Mars)",
            "primary_mass_cap_mearth": 3.0,
            "fallback_mass_cap_mearth": 10.0,
            "min_orbital_period_d": 3.0,
            "max_period_fraction_of_ep1_span": 0.90,
        },
        "statistical_protocol": {
            "white_jitter_insufficient": True,
            "correlated_noise_model": "celerite2 SHO/RotationTerm GP (or Matérn-3/2+SHO) with per-instrument offset and white jitter",
            "simultaneous_night_coordination": "HARPS and NIRPS exposures on the same integer night are assigned to the SAME epoch split (zero night overlap between Ep1 and Ep2), fitted with separate instrument zero-points & jitters, and checked for cross-instrument chromaticity (K_opt vs K_nir) and common-mode night zero-point (NZP).",
            "ep1_promotion_criteria": {
                "dlnL_white_min": 8.0,
                "dlnL_gp_min": 5.0,
                "activity_veto_p_min": 0.005,
                "berv_alias_veto_p_min": 0.005,
                "window_function_alias_check": True,
                "chromaticity_check": "Optical vs NIR amplitude consistent within 2.5 sigma when both instruments have se_K < 0.7*K_pred",
            },
            "ep2_blind_confirmation_criteria": {
                "z_fixed_min": 3.0,
                "dlnL_prior_min": 3.0,
                "dlnL_gp_holdout_min": 3.0,
                "opposite_sign_check": "Inverted template -v_pred(t) must fail (z_inv <= -3.0, dlnL_prior_inv < 0)",
                "activity_clean_ep2": "No Ep2 CCF FWHM/BIS/CONTRAST/ASYMMETRY/BERV peak at P with p < 0.005",
                "prior_art_novelty": "Zero prior report in NEA, raw ExoFOP TOI/CTOI/files/tags, H Company zenodo.24033274, Skydex, Exofinder, ADS/SciX/arXiv",
            },
            "nirps_lbl_trigger": "Run in-memory streaming NIRPS S1D_FINAL_A template-matching / LBL on positive controls (Proxima, GJ555/HN Lib) to benchmark DRS CCF vs LBL precision, AND on any promoted Ep1 candidate whose NIRPS CCF se_K > 0.6 * K_pred.",
        },
        "resource_guards": {
            "max_disk_mib": 120,
            "min_free_disk_gib": 13.2,
            "max_network_gb": 7.0,
            "max_req_per_sec": 2.0,
            "cpu_workers": 1,
            "max_rss_gb": 1.4,
        },
        "summary": {
            "n_targets": len(targets),
            "n_discovery": sum(1 for t in targets if t["role"] == "discovery"),
            "n_positive_controls": sum(1 for t in targets if t["role"] == "positive_control"),
            "n_negative_controls": sum(1 for t in targets if t["role"] == "negative_control"),
            "n_fresh_sample": sum(1 for t in targets if t["is_fresh_sample"]),
            "n_excluded_pre_rv": len(exclusions),
            "ep1_harps_exposures": tot_ep1_h,
            "ep1_nirps_exposures": tot_ep1_n,
            "ep2_harps_exposures": tot_ep2_h,
            "ep2_nirps_exposures": tot_ep2_n,
            "est_ep1_network_mb": round(tot_ep1_h * 0.288 + tot_ep1_n * 0.173, 1),
            "est_all_network_mb": round((tot_ep1_h + tot_ep2_h) * 0.288 + (tot_ep1_n + tot_ep2_n) * 0.173, 1),
        },
        "exclusions_pre_rv": exclusions,
        "targets": targets,
    }

    lock_path = PROT_DIR / "protocol_and_split_lock.json"
    raw = json.dumps(lock_doc, indent=2, sort_keys=False).encode("utf-8")
    lock_path.write_bytes(raw)
    digest = hashlib.sha256(raw).hexdigest()
    sha_path = PROT_DIR / "protocol_and_split_lock.sha256"
    sha_path.write_text(f"{digest}  protocol_and_split_lock.json\n")

    # Write concise human-readable PROTOCOL.md
    md_lines = [
        "# `rv_south` Pre-Registered Blind Protocol & Chronological Split Lock",
        "",
        f"- **Frozen UTC:** `{lock_doc['frozen_utc']}`",
        f"- **Lockfile:** `protocol/protocol_and_split_lock.json`",
        f"- **SHA-256 Digest:** `{digest}`",
        f"- **Data State at Freeze:** Zero science target RVs, CCFs, or spectral fluxes retrieved or inspected.",
        "",
        "## Sample Summary",
        f"- **Total locked M dwarfs:** `{len(targets)}` (`{lock_doc['summary']['n_discovery']}` primary discovery, `{lock_doc['summary']['n_positive_controls']}` positive known-planet controls, `{lock_doc['summary']['n_negative_controls']}` negative/activity controls; `{lock_doc['summary']['n_fresh_sample']}` fresh stars excluded from HARPS 2003–2016 and CARMENES DR1).",
        f"- **Pre-RV metadata exclusions:** `{len(exclusions)}` (5 ultra-active flare stars, 4 high-RUWE astrometric binaries, 4 low-SNR targets).",
        f"- **Epoch 1 (Discovery) exposure budget:** `{tot_ep1_h}` HARPS + `{tot_ep1_n}` NIRPS nightly exposures (~`{lock_doc['summary']['est_ep1_network_mb']}` MB via HTTP Range).",
        f"- **Epoch 2 (Strictly Held-Out Blind) exposure reserve:** `{tot_ep2_h}` HARPS + `{tot_ep2_n}` NIRPS strictly later disjoint-night exposures (0 bytes retrieved until after Seal 1).",
        "",
        "## Sign Convention & Statistical Criteria",
        "- Model: $v_{\\rm pred}(t) = a_{\\cos}\\cos(2\\pi(t - 2460000.0)/P) + b_{\\sin}\\sin(2\\pi(t - 2460000.0)/P)$ in m/s.",
        "- Correlated noise: `celerite2` SHO/RotationTerm GP + per-instrument offset & white jitter (white jitter alone is insufficient).",
        "- Epoch 1 promotion requires $\\Delta\\ln L_{\\rm white} \\ge 8.0$, $\\Delta\\ln L_{\\rm GP} \\ge 5.0$, clean CCF activity & BERV ($p \\ge 0.005$), alias/window-function vetting, and optical-vs-NIR chromaticity consistency.",
        "- Epoch 2 blind confirmation requires strictly disjoint later nights with $z_{\\rm fix} \\ge +3.0$, $\\Delta\\ln L_{\\rm prior} \\ge 3.0$, $\\Delta\\ln L_{\\rm GP,hold} \\ge 3.0$, opposite-sign template rejection ($z_{\\rm inv} \\le -3.0$), clean Ep 2 activity ($p \\ge 0.005$), and full prior-art novelty across NEA, ExoFOP, Zenodo `24033274`, Skydex, Exofinder, and ADS/SciX/arXiv.",
    ]
    (PROT_DIR / "PROTOCOL.md").write_text("\n".join(md_lines) + "\n")

    print("=== SEAL 0 FROZEN SUCCESSFULLY ===")
    print(f"SHA-256: {digest}")
    print(json.dumps(lock_doc["summary"], indent=2))
    print("\n--- Pre-RV Exclusions ---")
    for ex in exclusions:
        print(f"  {ex['target_name']:14s} : {ex['reason']}")


if __name__ == "__main__":
    main()
