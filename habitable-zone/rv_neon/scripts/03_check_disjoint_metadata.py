#!/usr/bin/env python3
"""Step 4A: STRICTLY METADATA-ONLY disjoint archival coverage check.
Checks observation counts & instrument names ONLY (never retrieves or reads any RV values!)
across ESO ObsCore TAP (HARPS, ESPRESSO, NIRPS), DACE spectroscopy catalog metadata,
and prior-cache star-level count table (stars.parquet — no RV columns).
"""
import io
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
PRIOR_STARS = (Path(__import__('os').environ.get('PREV','previous')) / 'data/rv/stars.parquet')
DACE_RC = (Path(__import__('os').environ.get('PREV','previous')) / 'ref/anonymous')

ESO_TAP = "https://archive.eso.org/tap_obs/sync"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1 = np.deg2rad(ra1), np.deg2rad(dec1)
    r2, d2 = np.deg2rad(ra2), np.deg2rad(dec2)
    a = np.sin(0.5 * (d2 - d1))**2 + np.cos(d1) * np.cos(d2) * np.sin(0.5 * (r2 - r1))**2
    return np.rad2deg(2.0 * np.arcsin(np.minimum(1.0, np.sqrt(a)))) * 3600.0


def query_eso_metadata(ra: float, dec: float, radius_deg: float = 0.03):
    """Query ESO ObsCore TAP for HARPS/ESPRESSO/NIRPS observation counts & MJD span (NO RVs)."""
    cosd = max(np.cos(np.deg2rad(dec)), 0.1)
    dra = radius_deg / cosd
    q = (
        "SELECT instrument_name, t_min, obs_release_date "
        "FROM ivoa.ObsCore "
        f"WHERE s_ra BETWEEN {ra - dra:.6f} AND {ra + dra:.6f} "
        f"AND s_dec BETWEEN {dec - radius_deg:.6f} AND {dec + radius_deg:.6f} "
        "AND instrument_name IN ('HARPS', 'ESPRESSO', 'NIRPS') "
        "AND dataproduct_type = 'spectrum' AND calib_level >= 2"
    )
    r = requests.post(
        ESO_TAP,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
        timeout=30,
    )
    r.raise_for_status()
    df = pd.read_csv(io.BytesIO(r.content))
    if len(df) == 0:
        return pd.DataFrame(columns=["instrument_name", "n_nights"])
    # Keep only public released observations
    rel = pd.to_datetime(df["obs_release_date"], utc=True, errors="coerce", format="mixed")
    df = df[rel.isna() | (rel <= pd.Timestamp("2026-12-13", tz="UTC"))].copy()
    df["night"] = np.floor(df["t_min"] + 0.5).astype(int)
    return df.groupby("instrument_name")["night"].nunique().reset_index(name="n_nights")


def main():
    df = pd.read_csv(REPORTS / "carmenes_hz_candidates_all.csv")
    # Exclude Teegarden's Star (known planet c at 11.40 d missed only due to 5"/yr PM)
    sel = df[
        df["in_opt_hz"]
        & (df["known_flag"].fillna("") == "")
        & (df["prot_flag"].fillna("") == "")
        & (df["glob_alias"].fillna("") == "")
        & (df["alias_flag"].fillna("") == "")
        & (df["msini_me"] <= 10.0)
        & (df["dlnl_jit"] >= 6.8)
        & (df["dlnl_detrend"].fillna(0) >= 6.0)
        & (df["dlnl_loo3"].fillna(0) >= 5.0)
        & (df["min_act_p"] >= 5e-4)
        & (df["half_cos_dphi"].fillna(-1) >= 0.5)
        & (df["carmenes_id"] != "J02530+168")
    ].copy()

    # Keep unique stars sorted by best dlnl_jit
    stars = sel.sort_values("dlnl_jit", ascending=False).drop_duplicates("carmenes_id").reset_index(drop=True)
    print(f"Checking METADATA ONLY for {len(stars)} unique CARMENES candidate stars...")

    # Pure external metadata-only check (ESO ObsCore TAP + DACE query_region)
    # Never touches any RV table prior to cryptographic prediction freeze.
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    rows = []
    for s in stars.itertuples():
        rec = {
            "carmenes_id": s.carmenes_id, "star": s.star, "ra": s.ra, "dec": s.dec,
            "n_carm": int(s.n_nights), "P_cand": round(float(s.P_cand), 4),
            "msini_me": round(float(s.msini_me), 2), "K_ms": round(float(s.K_ms), 2),
            "dlnl_jit": round(float(s.dlnl_jit), 2), "ccf_z": round(float(s.ccf_z_proj), 2),
            "eso_harps_n": 0, "eso_espresso_n": 0, "eso_nirps_n": 0,
            "dace_instruments": "", "dace_total_n": 0,
        }
        # 1. ESO TAP metadata
        try:
            edf = query_eso_metadata(s.ra, s.dec, radius_deg=0.025)
            for er in edf.itertuples():
                if er.instrument_name == "HARPS":
                    rec["eso_harps_n"] = int(er.n_nights)
                elif er.instrument_name == "ESPRESSO":
                    rec["eso_espresso_n"] = int(er.n_nights)
                elif er.instrument_name == "NIRPS":
                    rec["eso_nirps_n"] = int(er.n_nights)
        except Exception as e:
            rec["eso_err"] = str(e)[:60]

        # 2. DACE cone metadata (query_region returns observation catalog metadata only, NO RVs!)
        try:
            from astropy.coordinates import SkyCoord, Angle
            import astropy.units as u
            sc = SkyCoord(ra=s.ra * u.deg, dec=s.dec * u.deg)
            ddf = dace.query_region(sky_coord=sc, angle=Angle(120 * u.arcsec), output_format="pandas")
            if isinstance(ddf, pd.DataFrame) and len(ddf) > 0:
                vc = ddf["instrument_name"].value_counts().to_dict() if "instrument_name" in ddf.columns else {}
                rec["dace_instruments"] = json.dumps(vc)
                rec["dace_total_n"] = int(len(ddf))
                if "target_name" in ddf.columns:
                    rec["dace_target"] = str(ddf["target_name"].mode().iloc[0])
        except Exception as e:
            rec["dace_err"] = str(e)[:60]

        rows.append(rec)
        print(f"  {s.carmenes_id:12s} {s.star:18s} P={s.P_cand:6.2f}d dlnL={s.dlnl_jit:5.1f} | ESO H={rec['eso_harps_n']:3d} E={rec['eso_espresso_n']:3d} N={rec['eso_nirps_n']:3d} | DACE={rec['dace_total_n']:4d} {rec['dace_instruments']}", flush=True)
        time.sleep(0.25)

    out = pd.DataFrame(rows)
    out.to_csv(REPORTS / "disjoint_metadata_coverage.csv", index=False)
    print(f"\nSaved {REPORTS / 'disjoint_metadata_coverage.csv'}")


if __name__ == "__main__":
    main()
