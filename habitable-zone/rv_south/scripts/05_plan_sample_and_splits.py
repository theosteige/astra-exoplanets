#!/usr/bin/env python3
"""
Step 3A (Metadata-only): Inspect candidate M-dwarf sample (including early-M dwarfs
BP-RP >= 1.65 & M_G >= 7.2 plus GJ 367 control), check exact prior-exposure overlaps,
compute optimal chronological disjoint-night Ep1/Ep2 splits, and estimate HTTP Range
byte budgets BEFORE freezing the SHA-256 lock.
"""

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(".").resolve()
CAT_DIR = ROOT / "rv_south" / "catalog"
AUD_DIR = ROOT / "rv_south" / "audit"


def main():
    allc = pd.read_csv(CAT_DIR / "eso_p3_enriched_clusters.csv")
    harps_m = pd.read_parquet(CAT_DIR / "eso_p3_harps_post2022_meta.parquet")
    nirps_m = pd.read_parquet(CAT_DIR / "eso_p3_nirps_meta.parquet")
    aud = pd.read_csv(AUD_DIR / "prior_opened_exposures.csv")
    nea = pd.read_parquet(CAT_DIR / "nea_pscomppars_2026.parquet")

    # Extend M-dwarf definition cleanly to include early M0V (BP-RP >= 1.65 & M_G >= 7.2) + GJ367
    is_m_ext = (
        allc["is_mdwarf"].fillna(False)
        | ((allc["bp_rp"] >= 1.65) & (allc["M_G"] >= 7.2) & (allc["M_G"] < 17.5))
        | (allc["target_name"].isin(["GJ367"]))
    )
    cand = allc[is_m_ext & (allc["n_union_nights"] >= 35)].copy()
    cand = cand.sort_values("n_union_nights", ascending=False).reset_index(drop=True)

    # Fix known NEA planets by name for high-PM stars (Proxima, GJ699/Barnard, GJ9066/TZ Ari, etc.)
    manual_nea_map = {
        "Proxima": "Proxima Cen",
        "GJ699": "Barnard's star",
        "GJ9066": "GJ 9066",
        "GJ367": "GJ 367",
    }

    # Check exact exposures per cluster from raw metadata
    cal_pat = re.compile(r"^(SUN|SKY|MOON|JUPITER|SATURN|VENUS|MARS|URANUS|NEPTUNE|CALIB|THAR|FP|WAVE|FLAT|BIAS|DARK|SOLAR|DAYTIME|TEST)", re.I)
    harps_m = harps_m[~harps_m["target_name"].fillna("").str.match(cal_pat)].copy()
    nirps_m = nirps_m[~nirps_m["target_name"].fillna("").str.match(cal_pat)].copy()
    comb = pd.concat([
        harps_m[["dp_id", "instrument_name", "target_name", "s_ra", "s_dec", "t_min", "t_exptime", "snr", "night", "proposal_id"]],
        nirps_m[["dp_id", "instrument_name", "target_name", "s_ra", "s_dec", "t_min", "t_exptime", "snr", "night", "proposal_id"]],
    ], ignore_index=True)

    # Check which targets had ANY prior post-2022 HARPS or NIRPS opened in our audit
    aud_p22 = aud[aud["n_post2022"] > 0]
    aud_nirps_stars = set(aud[aud["instrument"].str.contains("NIRPS", na=False)]["star"].tolist())
    # Known name mapping from audit: J14342-125 = GJ555/HN Lib, J16554-083N = GJ643, J01048-181 = GJ1028
    prior_nirps_map = {
        "GJ555": (60036.0, 60547.0, "rv_neon J14342-125 NIRPS"),
        "GJ643": (60036.0, 60570.0, "rv_neon J16554-083N NIRPS"),
    }

    rows = []
    tot_h_exp_ep1 = 0
    tot_n_exp_ep1 = 0
    tot_h_exp_all = 0
    tot_n_exp_all = 0

    for _, r in cand.iterrows():
        ra0, dec0 = r["ra_deg"], r["dec_deg"]
        cosd = max(np.cos(np.deg2rad(dec0)), 0.05)
        sep = np.hypot((comb["s_ra"] - ra0) * cosd * 3600.0, (comb["s_dec"] - dec0) * 3600.0)
        sub = comb[sep <= 30.0].copy()
        sub_h = sub[sub["instrument_name"] == "HARPS"]
        sub_n = sub[sub["instrument_name"] == "NIRPS"]

        nights = sorted(sub["night"].unique().tolist())
        n_tot = len(nights)
        # Split strictly chronologically: earliest 60% of unique nights -> Ep1, latest 40% -> Ep2
        # If there is a natural seasonal gap (>15 d) between 45% and 70% of nights, snap split to the largest gap!
        i_lo = max(15, int(0.45 * n_tot))
        i_hi = min(n_tot - 12, int(0.70 * n_tot))
        best_split_idx = int(0.60 * n_tot)
        best_gap = 0
        if i_hi > i_lo:
            gaps = [nights[i] - nights[i - 1] for i in range(i_lo, i_hi + 1)]
            j_max = int(np.argmax(gaps))
            if gaps[j_max] >= 10:
                best_split_idx = i_lo + j_max
                best_gap = gaps[j_max]
            else:
                best_gap = nights[best_split_idx] - nights[best_split_idx - 1]
        else:
            best_gap = nights[best_split_idx] - nights[best_split_idx - 1]

        split_night = nights[best_split_idx - 1]  # Ep1 <= split_night; Ep2 > split_night
        # Guard: if star had prior opened NIRPS in rv_neon (GJ555, GJ643), ensure split_night >= prior max night so Ep2 is 100% unopened!
        prior_note = ""
        if r["target_name"] in prior_nirps_map:
            pmin, pmax, plab = prior_nirps_map[r["target_name"]]
            prior_note = f"{plab} ({int(pmin)}-{int(pmax)})"
            split_night = max(split_night, int(pmax))
            best_gap = min([n for n in nights if n > split_night], default=split_night) - split_night

        ep1 = sub[sub["night"] <= split_night]
        ep2 = sub[sub["night"] > split_night]
        h1_n = ep1[ep1["instrument_name"] == "HARPS"]["night"].nunique()
        n1_n = ep1[ep1["instrument_name"] == "NIRPS"]["night"].nunique()
        h2_n = ep2[ep2["instrument_name"] == "HARPS"]["night"].nunique()
        n2_n = ep2[ep2["instrument_name"] == "NIRPS"]["night"].nunique()
        u1 = ep1["night"].nunique()
        u2 = ep2["night"].nunique()

        # Cap per-night exposures in fetch estimate (e.g. up to 2 highest-SNR exposures/night/inst, or all if <=150)
        h1_e = len(ep1[ep1["instrument_name"] == "HARPS"].sort_values("snr", ascending=False).groupby("night").head(2))
        n1_e = len(ep1[ep1["instrument_name"] == "NIRPS"].sort_values("snr", ascending=False).groupby("night").head(2))
        h2_e = len(ep2[ep2["instrument_name"] == "HARPS"].sort_values("snr", ascending=False).groupby("night").head(2))
        n2_e = len(ep2[ep2["instrument_name"] == "NIRPS"].sort_values("snr", ascending=False).groupby("night").head(2))

        tot_h_exp_ep1 += h1_e
        tot_n_exp_ep1 += n1_e
        tot_h_exp_all += h1_e + h2_e
        tot_n_exp_all += n1_e + n2_e

        # Check NEA
        nea_host = r["nea26_hostname"] if pd.notna(r["nea26_hostname"]) and str(r["nea26_hostname"]) else manual_nea_map.get(r["target_name"], "")
        nea_pers = r["nea26_periods"] if pd.notna(r["nea26_periods"]) else ""
        if nea_host and not nea_pers:
            sub_nea = nea[nea["hostname"].str.lower() == nea_host.lower()]
            nea_pers = ",".join(f"{x:.2f}" for x in sorted(sub_nea["pl_orbper"].dropna()))

        rows.append({
            "target_name": r["target_name"],
            "ruwe": round(float(r["ruwe"]), 2) if pd.notna(r["ruwe"]) else np.nan,
            "mass": round(float(r["mass_msun"]), 2) if pd.notna(r["mass_msun"]) else np.nan,
            "teff": int(r["teff_k"]) if pd.notna(r["teff_k"]) else 0,
            "gmag": round(float(r["phot_g_mean_mag"]), 1) if pd.notna(r["phot_g_mean_mag"]) else np.nan,
            "h_snr": round(float(r["harps_med_snr"]), 1) if pd.notna(r["harps_med_snr"]) else 0.0,
            "n_snr": round(float(r["nirps_med_snr"]), 1) if pd.notna(r["nirps_med_snr"]) else 0.0,
            "u1": u1, "h1": h1_n, "n1": n1_n,
            "gap_d": int(best_gap),
            "u2": u2, "h2": h2_n, "n2": n2_n,
            "split_mjd": int(split_night),
            "pre22_h": int(r["n_harps_pre2022_j2000"]),
            "carm": bool(r["in_carmenes_j2000"]),
            "nea": nea_host,
            "nea_P": nea_pers,
            "prior_note": prior_note,
        })

    df = pd.DataFrame(rows)
    pd.set_option("display.max_rows", 100)
    pd.set_option("display.max_columns", 25)
    pd.set_option("display.width", 260)
    print(f"Total M-dwarf candidates with >=35 union nights: {len(df)}")
    print(df.to_string(index=False))
    est_ep1_mb = (tot_h_exp_ep1 * 0.265 + tot_n_exp_ep1 * 0.175)
    est_all_mb = (tot_h_exp_all * 0.265 + tot_n_exp_all * 0.175)
    print(f"\nEstimated HTTP Range bandwidth (<=2 exp/night/inst):")
    print(f"  ALL {len(df)} stars Ep1 only: {tot_h_exp_ep1} HARPS + {tot_n_exp_ep1} NIRPS = {est_ep1_mb:.1f} MB ({est_ep1_mb/1024:.2f} GB)")
    print(f"  ALL {len(df)} stars Ep1+Ep2:  {tot_h_exp_all} HARPS + {tot_n_exp_all} NIRPS = {est_all_mb:.1f} MB ({est_all_mb/1024:.2f} GB)")


if __name__ == "__main__":
    main()
