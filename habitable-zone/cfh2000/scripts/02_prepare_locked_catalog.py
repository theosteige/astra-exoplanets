#!/usr/bin/env python3
"""Prepare and lock the Gaia DR4 static target & candidate control-star table for ./cfh2000
strictly from local static files BEFORE requesting any new CADC images.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path("long211/scripts").resolve()))
from astrom_core import (
    TARGET_SID,
    propagate_gaia_cov_2x2,
    propagate_gaia_dr4,
    timing_and_geometry,
)

# Nominal MJD starts from CAOM-2 metadata (01b_caom2_detail.json)
EPOCHS_META = {
    "476857o": {"mjd_start": 51220.2967824, "exptime": 180.0},
    "476869o": {"mjd_start": 51220.3387153, "exptime": 180.0},
    "476881o": {"mjd_start": 51220.3788773, "exptime": 180.0},
    "531859p": {"mjd_start": 51668.2314342, "exptime": 5.0},
    "531862p": {"mjd_start": 51668.2433834, "exptime": 300.0},
    "531870p": {"mjd_start": 51668.2821636, "exptime": 300.0},
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    df = pd.read_parquet("cfh2000/data/gaia_dr4_field_cfh12k.parquet")
    tgt_rows = df[df["source_id"] == TARGET_SID]
    assert len(tgt_rows) == 1, "Target missing from local Gaia DR4 table"
    tgt = tgt_rows.iloc[0]
    ra0, dec0 = float(tgt["ra"]), float(tgt["dec"])

    # Compute nearest Gaia neighbor separation for every source (vectorized in tangent plane)
    a0, d0 = math.radians(ra0), math.radians(dec0)
    ra_r = np.radians(df["ra"].to_numpy(dtype=float))
    dec_r = np.radians(df["dec"].to_numpy(dtype=float))
    x_as = (ra_r - a0) * math.cos(d0) * 206264.806247
    y_as = (dec_r - d0) * 206264.806247
    # Restrict neighbor search to within 0.40 deg (~24') of target (more than enough for any chip covering target)
    m_work = (np.abs(x_as) <= 1500.0) & (np.abs(y_as) <= 1500.0)
    dfw = df.loc[m_work].copy().reset_index(drop=True)
    xw = x_as[m_work]
    yw = y_as[m_work]
    dx = xw[:, None] - xw[None, :]
    dy = yw[:, None] - yw[None, :]
    dist = np.hypot(dx, dy)
    np.fill_diagonal(dist, np.inf)
    dfw["nearest_gaia_arcsec"] = dist.min(axis=1)

    # Propagate all stars to both 1999.115 (476857) and 2000.339 (531859) and compute 1D Gaia propagated errors
    ep_summaries = {}
    for key, em in EPOCHS_META.items():
        tg = timing_and_geometry(em["mjd_start"], em["exptime"], ra0, dec0)
        ep_summaries[key] = tg

    # Compute propagated Gaia DR4 1D error at 2000.339 (531859) and 1999.115 (476857)
    for tag, mjd_mid in [
        ("1999", EPOCHS_META["476857o"]["mjd_start"] + 90.0 / 86400.0),
        ("2000", EPOCHS_META["531859p"]["mjd_start"] + 2.5 / 86400.0),
    ]:
        xi, eta, pf_ra, pf_dec, dt_yr = propagate_gaia_dr4(dfw, mjd_mid, ra0, dec0)
        dfw[f"xi_{tag}_mas"] = xi
        dfw[f"eta_{tag}_mas"] = eta
        sig_1d = np.full(len(dfw), np.nan)
        for i, row in dfw.iterrows():
            if pd.notna(row["pmra_error"]) and pd.notna(row["parallax_error"]):
                C = propagate_gaia_cov_2x2(row, dt_yr, float(pf_ra[i]), float(pf_dec[i]))
                sig_1d[i] = math.sqrt(0.5 * (C[0, 0] + C[1, 1]))
        dfw[f"gaia_sig1d_{tag}_mas"] = sig_1d

    # Apply pre-registered Gaia-only clean control selection cuts (identical to long211/PROTOCOL.md,
    # adapted for 17-18 yr propagation: gaia_sig1d < 4.5 mas so fainter 300s/180s controls are also eligible,
    # and excluding target itself!)
    is_target = dfw["source_id"] == TARGET_SID
    m_gaia_clean = (
        (~is_target)
        & dfw["astrometric_params"].isin([31, 95])
        & (~dfw["in_long211_nss"].fillna(False))
        & (~dfw["unreliable_astrometry"].fillna(True).astype(bool))
        & (dfw["blended"].fillna(1) == 0)
        & (dfw["ruwe"].fillna(99.0) < 1.25)
        & (dfw["ipd_frac_multi_peak"].fillna(99.0) == 0)
        & (dfw["astrometric_excess_noise"].fillna(99.0) < 0.5)
        & dfw["bp_rp"].notna()
        & (dfw["nearest_gaia_arcsec"] > 4.0)
        & (dfw["gaia_sig1d_2000_mas"] < 4.5)
    )
    dfw["is_target"] = is_target
    dfw["is_clean_control_candidate"] = m_gaia_clean
    dfw["is_red_color_matched"] = m_gaia_clean & (dfw["bp_rp"] >= 1.9) & (dfw["bp_rp"] <= 2.9)

    out_pq = Path("cfh2000/data/gaia_dr4_locked_field.parquet")
    dfw.to_parquet(out_pq, index=False)

    # Compute exact target propagation and Gaia covariance at both epochs
    tgt_idx = dfw.index[dfw["is_target"]].tolist()[0]
    tgt_row = dfw.loc[tgt_idx]
    tgt_props = {}
    for key, em in EPOCHS_META.items():
        mjd_mid = em["mjd_start"] + 0.5 * em["exptime"] / 86400.0
        xi, eta, pf_ra, pf_dec, dt_yr = propagate_gaia_dr4(dfw.iloc[[tgt_idx]], mjd_mid, ra0, dec0)
        C = propagate_gaia_cov_2x2(tgt_row, dt_yr, float(pf_ra[0]), float(pf_dec[0]))
        # Also parallax-only shift
        plx = float(tgt_row["parallax"])
        tgt_props[key] = {
            "mjd_mid_utc": mjd_mid,
            "epoch_jyr_tcb": 2017.5 + dt_yr,
            "dt_yr_from_2017_5": dt_yr,
            "xi_gaia6p_mas": float(xi[0]),
            "eta_gaia6p_mas": float(eta[0]),
            "parallax_factor_ra": float(pf_ra[0]),
            "parallax_factor_dec": float(pf_dec[0]),
            "parallax_shift_ra_mas": plx * float(pf_ra[0]),
            "parallax_shift_dec_mas": plx * float(pf_dec[0]),
            "gaia_cov_2x2_mas2": C.tolist(),
            "gaia_sigma_ra_mas": float(math.sqrt(C[0, 0])),
            "gaia_sigma_dec_mas": float(math.sqrt(C[1, 1])),
            "zenith_dist_deg": ep_summaries[key]["zenith_dist_deg"],
            "sec_z": ep_summaries[key]["sec_z"],
            "pa_zenith_deg": ep_summaries[key]["pa_zenith_deg"],
            "antizenith_unit_en": ep_summaries[key]["antizenith_unit_en"],
        }

    # Check how many clean controls lie within 7' and 12' of target (and bright G<18 vs faint G<20)
    r_arcmin = np.hypot(
        (dfw["ra"] - ra0) * math.cos(d0) * 60.0,
        (dfw["dec"] - dec0) * 60.0,
    )
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "locked_field_parquet": str(out_pq),
        "locked_field_sha256": sha256_file(out_pq),
        "n_total_within_25arcmin": int(len(dfw)),
        "n_clean_control_candidates_25arcmin": int(m_gaia_clean.sum()),
        "n_clean_control_candidates_10arcmin": int((m_gaia_clean & (r_arcmin <= 10.0)).sum()),
        "n_clean_control_candidates_10arcmin_G_lt_18": int((m_gaia_clean & (r_arcmin <= 10.0) & (dfw["phot_g_mean_mag"] < 18.0)).sum()),
        "n_red_color_matched_10arcmin": int((dfw["is_red_color_matched"] & (r_arcmin <= 10.0)).sum()),
        "target_gaia_dr4": {
            "source_id": int(TARGET_SID),
            "ra_2017_5_deg": ra0,
            "dec_2017_5_deg": dec0,
            "parallax_mas": float(tgt_row["parallax"]),
            "parallax_error_mas": float(tgt_row["parallax_error"]),
            "pmra_mas_yr": float(tgt_row["pmra"]),
            "pmra_error_mas_yr": float(tgt_row["pmra_error"]),
            "pmdec_mas_yr": float(tgt_row["pmdec"]),
            "pmdec_error_mas_yr": float(tgt_row["pmdec_error"]),
            "phot_g_mean_mag": float(tgt_row["phot_g_mean_mag"]),
            "bp_rp": float(tgt_row["bp_rp"]),
            "ruwe": float(tgt_row["ruwe"]),
            "rv_used_in_astrometry": float(tgt_row["rv_used_in_astrometry"]) if pd.notna(tgt_row["rv_used_in_astrometry"]) else None,
        },
        "target_epoch_predictions": tgt_props,
    }
    out_json = Path("cfh2000/data/gaia_dr4_locked_summary.json")
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
