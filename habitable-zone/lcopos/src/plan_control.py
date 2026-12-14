"""Stage 1: Pre-retrieval protocol, static Gaia DR3 roster, prediction, and frame ID lock.

Target: WASP-43 b (coj1m011 / fa19 Sinistro 1m, ip filter, 7 separate baseline nights +
5-frame midpoint burst on an 8th night).

Retrieves ONLY:
  1. Static Gaia DR3 catalog via GAVO TAP (dc.g-vo.org)
  2. Public LCO frame metadata (no pixel downloads; strips all signed URLs and version_set)
  3. Read-only NEA composite parameters from $PREV/ref/nasa_ps.dat

Writes immutable pre-retrieval protocol, separate prediction.json, separate frame_ids.json,
star roster, and SHA256 manifest BEFORE any image pixels are retrieved.
"""
import hashlib
import io
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy import coordinates as coord
from astropy import units as u
from astropy.time import Time
from scipy.spatial import cKDTree

from common import (
    EPIC_DEC,
    EPIC_RA,
    GAVO_TAP_URL,
    LCO_FRAMES_URL,
    PACE_SEC,
    PROTO,
    RECEIPTS,
    SRC,
    emit_json,
    peak_rss_mb,
    sha256_bytes,
    sha256_file,
    utc_now,
    write_immutable,
)

PLANET_NAME = "WASP-43 b"
TARGET_GAIA_DR3 = 3767805209112436736
INSTRUMENT = "fa19"
FILTER_NAME = "ip"
SITE_ID = "coj"
# Siding Spring Observatory, Australia (LCO site coj)
COJ_LOC = coord.EarthLocation.from_geodetic(
    lon=149.0706 * u.deg, lat=-31.2729 * u.deg, height=1116.0 * u.m
)

CLEAN_META_FIELDS = (
    "id",
    "basename",
    "SITEID",
    "TELID",
    "INSTRUME",
    "FILTER",
    "EXPTIME",
    "RLEVEL",
    "OBSTYPE",
    "OBJECT",
    "PROPID",
    "DATE_OBS",
    "DAY_OBS",
    "public_date",
)


def sep_deg(ra1, dec1, ra2, dec2):
    r1, d1 = np.radians(ra1), np.radians(dec1)
    r2, d2 = np.radians(ra2), np.radians(dec2)
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return float(np.degrees(np.arccos(np.clip(c, -1.0, 1.0))))


def unit_xyz(ra_deg, dec_deg):
    a, d = np.radians(ra_deg), np.radians(dec_deg)
    return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]


def load_nea_target():
    nea_path = Path(os.environ["PREV"]) / "ref" / "nasa_ps.dat"
    cols = [
        "pl_name",
        "hostname",
        "gaia_dr2_id",
        "tran_flag",
        "ttv_flag",
        "ra",
        "dec",
        "sy_pmra",
        "sy_pmdec",
        "pl_orbper",
        "pl_orbpererr1",
        "pl_orbpererr2",
        "pl_tranmid",
        "pl_tranmiderr1",
        "pl_tranmiderr2",
        "pl_tranmid_systemref",
        "pl_trandur",
        "pl_trandurerr1",
        "pl_trandep",
        "pl_trandeperr1",
        "pl_ratror",
        "pl_ratdor",
        "pl_orbincl",
        "sy_vmag",
        "sy_gaiamag",
        "st_teff",
        "st_rad",
    ]
    df = pd.read_csv(nea_path, usecols=cols, low_memory=False)
    sub = df[df["pl_name"] == PLANET_NAME]
    assert len(sub) == 1
    row = sub.iloc[0].to_dict()
    sep = sep_deg(EPIC_RA, EPIC_DEC, float(row["ra"]), float(row["dec"]))
    assert sep > 12.0, f"Too close to EPIC 211904757: {sep:.2f} deg"
    row["sep_from_epic211_deg"] = round(sep, 4)
    row["nea_catalog_sha256"] = sha256_file(nea_path)
    return row


def fetch_gaia_dr3(ra, dec):
    adql = (
        "SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, "
        "phot_bp_mean_mag, phot_rp_mean_mag, phot_bp_rp_excess_factor, "
        "ruwe, astrometric_excess_noise "
        "FROM gaia.dr3lite "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, 0.36)) "
        "AND phot_g_mean_mag < 20.5"
    )
    t0 = utc_now()
    r = requests.post(
        GAVO_TAP_URL,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=(15, 60),
    )
    assert r.status_code == 200, (r.status_code, r.text[:200])
    raw_bytes = r.content
    t1 = utc_now()
    receipt = {
        "service": GAVO_TAP_URL,
        "table": "gaia.dr3lite",
        "adql": adql,
        "start_utc": t0,
        "end_utc": t1,
        "status": r.status_code,
        "bytes": len(raw_bytes),
        "sha256": sha256_bytes(raw_bytes),
    }
    g = pd.read_csv(io.StringIO(raw_bytes.decode("utf-8")))
    g["bp_rp"] = g["phot_bp_mean_mag"] - g["phot_rp_mean_mag"]
    g = g.sort_values("source_id").reset_index(drop=True)
    return g, receipt


def fetch_lco_metadata(ra, dec):
    rows = []
    pages = []
    limit = 100
    for page in range(10):
        params = {
            "covers": f"POINT({ra:.6f} {dec:.6f})",
            "RLEVEL": 91,
            "OBSTYPE": "EXPOSE",
            "INSTRUME": INSTRUMENT,
            "FILTER": FILTER_NAME,
            "limit": limit,
            "offset": page * limit,
        }
        t0 = utc_now()
        r = requests.get(LCO_FRAMES_URL, params=params, timeout=(10, 30))
        t1 = utc_now()
        assert r.status_code == 200, r.status_code
        payload = r.json()
        res = payload.get("results", [])
        pages.append(
            {
                "endpoint": LCO_FRAMES_URL,
                "params": params,
                "start_utc": t0,
                "end_utc": t1,
                "status": r.status_code,
                "n_results": len(res),
                "bytes": len(r.content),
            }
        )
        for item in res:
            if item.get("FILTER") != FILTER_NAME or item.get("SITEID") != SITE_ID:
                continue
            rec = {k: item.get(k) for k in CLEAN_META_FIELDS}
            coords = np.asarray(item["area"]["coordinates"][0], dtype=float)
            ras = np.mod(coords[:, 0], 360.0)
            decs = coords[:, 1]
            rec["ra_min"] = float(ras.min())
            rec["ra_max"] = float(ras.max())
            rec["dec_min"] = float(decs.min())
            rec["dec_max"] = float(decs.max())
            rows.append(rec)
        if len(res) < limit:
            break
        time.sleep(PACE_SEC)

    df = pd.DataFrame(rows).drop_duplicates(subset=["id"]).sort_values("DATE_OBS").reset_index(drop=True)
    receipt = {
        "endpoint": LCO_FRAMES_URL,
        "pages": pages,
        "total_bytes": sum(p["bytes"] for p in pages),
        "n_frames_filtered": int(len(df)),
    }
    return df, receipt


def limb_darkened_transit_loss(dt_days, P, Rp_Rs, a_Rs, inc_deg, u1=0.45, u2=0.22):
    """Disk-integrated quadratic limb-darkened transit loss for ip-band K7V star (primary transit only)."""
    phi = 2.0 * np.pi * dt_days / P
    inc = np.radians(inc_deg)
    z = a_Rs * np.sqrt(np.sin(phi) ** 2 + (np.cos(phi) * np.cos(inc)) ** 2)
    f_star = np.pi * (1.0 - u1 / 3.0 - u2 / 6.0)
    nr, nt = 60, 120
    r_edges = np.linspace(0.0, Rp_Rs, nr + 1)
    r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
    dr = r_edges[1:] - r_edges[:-1]
    theta = np.linspace(0.0, 2.0 * np.pi, nt, endpoint=False)
    dtheta = 2.0 * np.pi / nt
    rr, tt = np.meshgrid(r_mid, theta, indexing="ij")
    dA = (r_mid[:, None] * dr[:, None]) * dtheta

    losses = []
    for phi_i, zi in zip(np.atleast_1d(phi), np.atleast_1d(z)):
        if np.cos(phi_i) <= 0.0 or zi >= 1.0 + Rp_Rs:
            losses.append(0.0)
            continue
        x = zi + rr * np.cos(tt)
        y = rr * np.sin(tt)
        rho2 = x * x + y * y
        inside = rho2 < 1.0
        mu = np.sqrt(np.maximum(0.0, 1.0 - rho2))
        I_mu = 1.0 - u1 * (1.0 - mu) - u2 * (1.0 - mu) ** 2
        blocked = float(np.sum(np.where(inside, I_mu * dA, 0.0)))
        losses.append(blocked / f_star)
    return np.array(losses, dtype=float)


def build_protocol():
    manifest_path = PROTO / "pre_retrieval_manifest.json"
    assert not manifest_path.exists(), "Pre-retrieval manifest already exists! Refusing to modify."

    nea = load_nea_target()
    ra0, dec0 = float(nea["ra"]), float(nea["dec"])
    P = float(nea["pl_orbper"])
    T0 = float(nea["pl_tranmid"])
    dur_hr = float(nea["pl_trandur"])
    rp_rs = float(nea["pl_ratror"])
    a_rs = float(nea["pl_ratdor"])
    inc_deg = float(nea["pl_orbincl"])
    dep_cat_ppm = float(nea["pl_trandep"]) * 1e4
    dep_cat_err_ppm = float(nea["pl_trandeperr1"]) * 1e4

    gaia, gaia_receipt = fetch_gaia_dr3(ra0, dec0)
    time.sleep(PACE_SEC)

    frames, lco_receipt = fetch_lco_metadata(ra0, dec0)
    assert len(frames) >= 18, f"Unexpected frame count: {len(frames)}"

    now_ts = pd.Timestamp(utc_now())
    pub_ts = pd.to_datetime(frames["public_date"], utc=True, format="ISO8601")
    assert (pub_ts < now_ts).all(), "Found non-public frame!"

    t_utc = Time(frames["DATE_OBS"].tolist(), format="isot", scale="utc") + (
        frames["EXPTIME"].to_numpy(float) / 2.0
    ) * u.s
    sky = coord.SkyCoord(ra0 * u.deg, dec0 * u.deg, frame="icrs")
    ltt = t_utc.light_travel_time(sky, location=COJ_LOC)
    bjd_tdb = (t_utc.tdb + ltt).jd
    dt_d = ((bjd_tdb - T0 + 0.5 * P) % P) - 0.5 * P

    frames["bjd_tdb"] = bjd_tdb
    frames["dt_min"] = dt_d * 1440.0
    frames["phase"] = dt_d / P
    frames["pred_loss_ppm"] = (
        limb_darkened_transit_loss(dt_d, P, rp_rs, a_rs, inc_deg, u1=0.45, u2=0.22) * 1e6
    )

    # Strict multi-night split:
    # - transit_night = 2023-01-27 (the only night with in-transit exposures)
    # - closed = exact 5 consecutive frames closest to predicted transit midpoint (dt_min ~ 0)
    # - train = all 13 frames on 7 OTHER nights strictly out-of-transit (|dt_min| > 90 min, pred_loss_ppm == 0)
    # - excluded = all remaining 346 frames on 2023-01-27 (never retrieved)
    transit_night = "2023-01-27"
    tn_df = frames[frames["DAY_OBS"] == transit_night].copy()
    closest5 = tn_df.reindex(tn_df["dt_min"].abs().sort_values().index).head(5).sort_values("DATE_OBS")
    closed_ids = sorted(closest5["id"].astype(int).tolist())
    assert (closest5["dt_min"].abs() < 5.0).all(), closest5[["id", "dt_min"]]
    gaps_sec = np.diff(closest5["bjd_tdb"].to_numpy()) * 86400.0
    assert (gaps_sec < 120.0).all(), gaps_sec

    other_df = frames[(frames["DAY_OBS"] != transit_night) & (frames["dt_min"].abs() > 90.0)].copy()
    assert len(other_df) >= 12 and other_df["DAY_OBS"].nunique() >= 6
    assert (other_df["pred_loss_ppm"] == 0.0).all()
    train_ids = sorted(other_df["id"].astype(int).tolist())

    frames["role"] = np.select(
        [frames["id"].isin(closed_ids), frames["id"].isin(train_ids)],
        ["closed", "train"],
        default="excluded",
    )
    frames = frames.sort_values(["role", "DATE_OBS"]).reset_index(drop=True)

    active = frames[frames["role"].isin(["train", "closed"])]
    assert len(active) == len(train_ids) + len(closed_ids)
    ra_lo = float(active["ra_min"].max()) + 0.012  # 43" edge margin (> 36 pix = 14")
    ra_hi = float(active["ra_max"].min()) - 0.012
    dec_lo = float(active["dec_min"].max()) + 0.012
    dec_hi = float(active["dec_max"].min()) - 0.012

    # Propagate Gaia DR3 J2016.0 positions to epoch 2023.0 (dt = +7.0 yr)
    dt_yr = 7.0
    gaia["a23"] = gaia["ra"] + gaia["pmra"].fillna(0.0) * dt_yr / 3.6e6 / np.cos(np.radians(gaia["dec"]))
    gaia["d23"] = gaia["dec"] + gaia["pmdec"].fillna(0.0) * dt_yr / 3.6e6
    xyz = unit_xyz(gaia["a23"].to_numpy(), gaia["d23"].to_numpy())
    gaia["sep_arcsec"] = cKDTree(xyz).query(xyz, k=2)[0][:, 1] * 206264.806

    is_target = gaia["source_id"] == TARGET_GAIA_DR3
    assert int(is_target.sum()) == 1, "Target Gaia DR3 source_id not found!"

    in_box = (
        (gaia["a23"] >= ra_lo)
        & (gaia["a23"] <= ra_hi)
        & (gaia["d23"] >= dec_lo)
        & (gaia["d23"] <= dec_hi)
    )
    eligible_comp = (
        (~is_target)
        & in_box
        & (gaia["sep_arcsec"] > 10.0)
        & gaia["phot_g_mean_mag"].between(10.8, 18.0)
        & gaia["bp_rp"].between(0.1, 3.8)
        & gaia["ruwe"].between(0.70, 1.40)
        & (gaia["phot_bp_rp_excess_factor"] < 1.35)
        & (gaia["astrometric_excess_noise"] < 1.0)
    )
    roster = gaia[is_target | eligible_comp].copy().sort_values("source_id").reset_index(drop=True)
    roles = []
    for sid in roster["source_id"]:
        if int(sid) == TARGET_GAIA_DR3:
            roles.append("science")
        else:
            bucket = int(hashlib.sha256(f"lcopos-wasp43-{int(sid)}".encode()).hexdigest()[:8], 16) % 4
            roles.append("audit" if bucket == 0 else "fit")
    roster["role"] = roles

    field_df = gaia[["source_id", "a23", "d23", "phot_g_mean_mag", "bp_rp"]].copy()

    mid_bjd = float(closest5["bjd_tdb"].mean())
    epochs = (mid_bjd - T0) / P
    sig_mid_min = float(np.hypot(float(nea["pl_tranmiderr1"]), epochs * float(nea["pl_orbpererr1"])) * 1440.0)
    pred_mean_ppm = float(closest5["pred_loss_ppm"].mean())
    ld_lo = float(
        limb_darkened_transit_loss(
            closest5["dt_min"].to_numpy() / 1440.0, P, rp_rs, a_rs, inc_deg, u1=0.30, u2=0.22
        ).mean()
        * 1e6
    )
    ld_hi = float(
        limb_darkened_transit_loss(
            closest5["dt_min"].to_numpy() / 1440.0, P, rp_rs, a_rs, inc_deg, u1=0.60, u2=0.22
        ).mean()
        * 1e6
    )
    # Ephemeris shift sensitivity over +/- 1.5 sigma (~ +/- 11.8 min, covering known ~8 min refinement)
    ephem_minus = float(
        limb_darkened_transit_loss(
            (closest5["dt_min"].to_numpy() - 1.5 * sig_mid_min) / 1440.0, P, rp_rs, a_rs, inc_deg
        ).mean()
        * 1e6
    )
    ephem_plus = float(
        limb_darkened_transit_loss(
            (closest5["dt_min"].to_numpy() + 1.5 * sig_mid_min) / 1440.0, P, rp_rs, a_rs, inc_deg
        ).mean()
        * 1e6
    )

    h_field = write_immutable(PROTO / "field.csv", field_df.to_csv(index=False).encode("utf-8"))
    h_roster = write_immutable(PROTO / "positions.csv", roster.to_csv(index=False).encode("utf-8"))
    h_frames = write_immutable(PROTO / "frames.csv", frames.to_csv(index=False).encode("utf-8"))
    h_gaia_rec = write_immutable(RECEIPTS / "gaia_dr3_receipt.json", emit_json(gaia_receipt))
    h_lco_rec = write_immutable(RECEIPTS / "lco_metadata_receipt.json", emit_json(lco_receipt))

    frame_ids_doc = {
        "created_utc": utc_now(),
        "target": PLANET_NAME,
        "gaia_dr3_source_id": TARGET_GAIA_DR3,
        "instrument": INSTRUMENT,
        "site": SITE_ID,
        "filter": FILTER_NAME,
        "train_nights": sorted(other_df["DAY_OBS"].unique().tolist()),
        "closed_night": transit_night,
        "train_ids": train_ids,
        "closed_ids": closed_ids,
        "excluded_same_night_ids": sorted(
            frames[frames["role"] == "excluded"]["id"].astype(int).tolist()
        ),
        "n_train": len(train_ids),
        "n_closed": len(closed_ids),
        "n_train_nights": int(other_df["DAY_OBS"].nunique()),
    }
    h_fids = write_immutable(PROTO / "frame_ids.json", emit_json(frame_ids_doc))

    prediction_doc = {
        "created_utc": utc_now(),
        "target": PLANET_NAME,
        "gaia_dr3_source_id": TARGET_GAIA_DR3,
        "sep_from_epic211_deg": nea["sep_from_epic211_deg"],
        "nea_catalog_sha256": nea["nea_catalog_sha256"],
        "ephemeris": {
            "period_days": P,
            "period_err_days": float(nea["pl_orbpererr1"]),
            "t0_hjd": T0,
            "t0_err_days": float(nea["pl_tranmiderr1"]),
            "duration_hr": dur_hr,
            "rp_over_rs": rp_rs,
            "a_over_rs": a_rs,
            "inclination_deg": inc_deg,
            "ttv_flag": int(nea["ttv_flag"]),
            "epochs_to_control": round(epochs, 2),
            "propagated_mid_1sigma_min": round(sig_mid_min, 2),
        },
        "predicted_depth": {
            "nea_catalog_trandep_ppm": round(dep_cat_ppm, 1),
            "nea_catalog_trandep_err_ppm": round(dep_cat_err_ppm, 1),
            "rp_over_rs_sq_ppm": round((rp_rs ** 2) * 1e6, 1),
            "ip_ld_mean_5frame_loss_ppm": round(pred_mean_ppm, 1),
            "ip_ld_u1_range_ppm": [round(min(ld_lo, ld_hi), 1), round(max(ld_lo, ld_hi), 1)],
            "ephem_1p5sigma_range_ppm": [round(min(ephem_minus, ephem_plus), 1), round(max(ephem_minus, ephem_plus), 1)],
            "per_frame_pred_loss_ppm": [
                {
                    "id": int(r.id),
                    "date_obs": r.DATE_OBS,
                    "dt_min": round(float(r.dt_min), 2),
                    "pred_loss_ppm": round(float(r.pred_loss_ppm), 1),
                }
                for r in closest5.itertuples()
            ],
        },
        "calibration_success_criteria": {
            "direction": "positive_dimming_loss_ppm",
            "primary_aperture_pix": 20,
            "aperture_triplet_pix": [18, 20, 22],
            "sky_annulus_pix": [25, 35],
            "expected_recovery_note": (
                "Recover unambiguous dimming consistent with ~25,500-27,500 ppm (within 3-sigma "
                "visit-blocked uncertainty or +/-20% relative depth), while symmetric dim/brighten "
                "injections recover injected amplitudes linearly and leave-one-visit-out / "
                "leave-one-star-out / audit-star controls remain consistent with zero."
            ),
        },
    }
    h_pred = write_immutable(PROTO / "prediction.json", emit_json(prediction_doc))

    protocol_md = f"""# Pre-Retrieval Blind Positive Control Protocol

- **Created (UTC)**: `{utc_now()}`
- **Target**: `{PLANET_NAME}` (`Gaia DR3 {TARGET_GAIA_DR3}`, `G = {float(nea['sy_gaiamag']):.3f}`, `sep = {nea['sep_from_epic211_deg']:.2f} deg` from EPIC 211904757)
- **Instrument / Filter / Site**: LCO 1m Sinistro `{INSTRUMENT}` on `coj1m011` (`{SITE_ID}`), `{FILTER_NAME}` band (`RLEVEL=91`, public archive; 30 s full-frame baseline visits, 20 s central-2k burst exposures — linear ratio cancels exposure time)
- **Prior Training-Only QA Note**: An initial `WASP-52 b` (`fa04`/`ip`/90 s) protocol was aborted during Stage 2 training-only QA (0 closed frames fetched; see `receipts/aborted_wasp52_qa.json`) after detecting hard CCD saturation (`BPM == 2`, 147–152 kADU) in 12/15 training frames.
- **Design**: Strict multi-night positive control calibrating single-burst (5 consecutive in-transit exposures centered on predicted midpoint on `{transit_night}`) depth recovery against {frame_ids_doc['n_train_nights']} independent out-of-transit baseline nights (`{', '.join(frame_ids_doc['train_nights'])}`, {frame_ids_doc['n_train']} frames total, all `|dt| > 90 min`). All remaining frames (same-night wings/ingress and any frame with `|dt| <= 90 min`) are excluded and never retrieved.

## Blinding & Two-Stage Cryptographic Seal

1. **Stage 1 (Pre-Retrieval Seal — this manifest)**: Freeze target selection, Gaia DR3 comparison/audit star roster (`positions.csv`: 1 science + {int((roster['role']=='fit').sum())} fit + {int((roster['role']=='audit').sum())} audit), neighbor catalog (`field.csv`: {len(field_df)} sources with `G < 20.5`), frame allocation (`frame_ids.json`, `frames.csv`), and transit depth prediction (`prediction.json`) with SHA256 BEFORE downloading any science pixels.
2. **Stage 2 (Training Calibration & Pre-Unblind Seal)**: Retrieve ONLY the 13 `train` stamps (73x73 pixels around predeclared coordinates; full FITS never stored on disk). Verify unsaturated linear pixel counts (`BPM == 0`, `sat_frac < 0.75`), calibrate circular aperture photometry (primary 20 pix; robustness triplet 18, 20, 22 pix; neighbor-masked clipped sky annulus 25–35 pix), robust multi-star differential calibration, visit-blocked error estimator, symmetric dim/brighten injection recovery, and leave-one-visit-out / leave-one-star-out / audit-star null controls. Seal the frozen algorithm and parameters in `protocol/pre_unblind_lock.json` + `.sha256`.
3. **Stage 3 (Single-Pass Unblind)**: Only after Stage 2 lock verification, retrieve the 5 held-out `closed` in-transit stamps and run the frozen pipeline unmodified to measure the transit depth and compare against `prediction.json`.

## Guardrails & Constraints

- No signed URLs, tokens, or local filesystem paths persisted anywhere under `lcopos/`.
- Only target + predeclared comparison stamps retained on disk (`< 65 MB` total; cumulative transfer `<= 1.45 GB`; pace `<= 0.65 req/s`; peak RSS `< 0.85 GB`).
- Positive control calibration only; no planet validation or candidate claim.
"""
    h_proto = write_immutable(PROTO / "PROTOCOL.md", protocol_md.encode("utf-8"))

    manifest = {
        "stage": "pre_retrieval_seal",
        "created_utc": utc_now(),
        "pixels_retrieved": False,
        "target": PLANET_NAME,
        "gaia_dr3_source_id": TARGET_GAIA_DR3,
        "inputs_sha256": {
            "lcopos/protocol/PROTOCOL.md": h_proto,
            "lcopos/protocol/prediction.json": h_pred,
            "lcopos/protocol/frame_ids.json": h_fids,
            "lcopos/protocol/frames.csv": h_frames,
            "lcopos/protocol/positions.csv": h_roster,
            "lcopos/protocol/field.csv": h_field,
            "lcopos/receipts/gaia_dr3_receipt.json": h_gaia_rec,
            "lcopos/receipts/lco_metadata_receipt.json": h_lco_rec,
            "lcopos/src/common.py": sha256_file(SRC / "common.py"),
            "lcopos/src/plan_control.py": sha256_file(SRC / "plan_control.py"),
        },
        "summary": {
            "n_train_frames": len(train_ids),
            "n_train_nights": int(other_df["DAY_OBS"].nunique()),
            "n_closed_frames": len(closed_ids),
            "n_excluded_frames": int((frames["role"] == "excluded").sum()),
            "n_roster_science": int((roster["role"] == "science").sum()),
            "n_roster_fit": int((roster["role"] == "fit").sum()),
            "n_roster_audit": int((roster["role"] == "audit").sum()),
            "n_field_sources": int(len(field_df)),
            "pred_ip_ld_mean_ppm": round(pred_mean_ppm, 1),
            "nea_trandep_ppm": round(dep_cat_ppm, 1),
        },
    }
    h_man = write_immutable(manifest_path, emit_json(manifest))
    write_immutable(
        PROTO / "pre_retrieval_manifest.sha256",
        f"{h_man}  lcopos/protocol/pre_retrieval_manifest.json\n".encode("utf-8"),
    )
    print(f"SEAL 1 (pre-retrieval) SHA256: {h_man}")
    print(json.dumps(manifest["summary"], indent=2))
    print(f"Peak RSS: {peak_rss_mb():.1f} MB")


def verify_stage1():
    manifest_path = PROTO / "pre_retrieval_manifest.json"
    sha_line = (PROTO / "pre_retrieval_manifest.sha256").read_text().strip().split()[0]
    actual = sha256_file(manifest_path)
    assert actual == sha_line, f"Manifest SHA mismatch: {actual} != {sha_line}"
    manifest = json.loads(manifest_path.read_bytes())
    for rel, expected in manifest["inputs_sha256"].items():
        got = sha256_file(Path(rel))
        assert got == expected, f"Tampered file {rel}: {got} != {expected}"
    return actual, manifest


if __name__ == "__main__":
    assert __debug__
    cmd = sys.argv[1] if len(sys.argv) > 1 else "build"
    if cmd == "build":
        build_protocol()
    elif cmd == "verify":
        h, m = verify_stage1()
        print("VERIFIED Stage 1 SHA256:", h, "summary:", m["summary"])
    else:
        raise ValueError(cmd)
