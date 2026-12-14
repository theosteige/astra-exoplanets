"""Scout LCO public 1m Sinistro frame metadata for known deep transiting giant planets.

Strictly metadata-only (no image pixel retrieval). Strips all signed URLs and version_set.
Paced at <= 0.60 req/s (>= 1.67 s between HTTP requests).
"""
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy import coordinates as coord
from astropy import units as u
from astropy.time import Time

LCO_FRAMES_URL = "https://archive-api.lco.global/frames/"
EPIC_RA = 130.34391
EPIC_DEC = 18.93380
PACE_SEC = 1.68

PRIORITY_NAMES = [
    "HATS-6 b",
    "WASP-43 b",
    "WASP-4 b",
    "WASP-19 b",
    "WASP-80 b",
    "HATS-18 b",
    "WASP-52 b",
    "HAT-P-32 b",
    "Qatar-2 b",
    "WASP-98 b",
    "HATS-2 b",
    "WASP-6 b",
    "WASP-39 b",
    "WASP-50 b",
    "WASP-46 b",
    "WASP-44 b",
    "WASP-10 b",
    "TrES-3 b",
    "HAT-P-12 b",
    "HAT-P-36 b",
    "WASP-23 b",
    "WASP-64 b",
    "HATS-13 b",
    "WASP-25 b",
]

CLEAN_FIELDS = (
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


def load_candidates():
    nea_path = Path(os.environ["PREV"]) / "ref" / "nasa_ps.dat"
    cols = [
        "pl_name",
        "hostname",
        "tran_flag",
        "ttv_flag",
        "ra",
        "dec",
        "pl_orbper",
        "pl_orbpererr1",
        "pl_tranmid",
        "pl_tranmiderr1",
        "pl_tranmid_systemref",
        "pl_trandur",
        "pl_trandep",
        "pl_ratror",
        "sy_gaiamag",
        "sy_vmag",
    ]
    df = pd.read_csv(nea_path, usecols=cols, low_memory=False)
    df["dep_pct"] = df["pl_trandep"].fillna((df["pl_ratror"] ** 2) * 100.0)
    sub = df[df["pl_name"].isin(PRIORITY_NAMES)].copy()
    sub["order"] = sub["pl_name"].map({n: i for i, n in enumerate(PRIORITY_NAMES)})
    sub = sub.sort_values("order").drop(columns=["order"]).reset_index(drop=True)
    for row in sub.itertuples():
        assert sep_deg(EPIC_RA, EPIC_DEC, row.ra, row.dec) > 15.0, row.pl_name
    return sub


def query_lco_1m(ra, dec, max_pages=4, telid="1m0a", last_t=[0.0], stats=None):
    rows = []
    limit = 100
    for page in range(max_pages):
        wait = PACE_SEC - (time.monotonic() - last_t[0])
        if wait > 0:
            time.sleep(wait)
        params = {
            "covers": f"POINT({ra:.6f} {dec:.6f})",
            "RLEVEL": 91,
            "OBSTYPE": "EXPOSE",
            "TELID": telid,
            "limit": limit,
            "offset": page * limit,
        }
        last_t[0] = time.monotonic()
        r = requests.get(LCO_FRAMES_URL, params=params, timeout=(10, 30))
        if stats is not None:
            stats["requests"] += 1
            stats["bytes"] += len(r.content)
        if r.status_code != 200:
            print(f"  HTTP {r.status_code} at offset {page*limit}", flush=True)
            break
        res = r.json().get("results", [])
        for item in res:
            # Strictly keep only clean non-URL metadata fields
            rec = {k: item.get(k) for k in CLEAN_FIELDS}
            # Only Sinistro cameras (fl* or fa*)
            inst = str(rec.get("INSTRUME") or "")
            if inst.startswith(("fl", "fa")):
                rows.append(rec)
        if len(res) < limit:
            break
    return rows


def compute_phase_summary(row, frames):
    if not frames:
        return []
    df = pd.DataFrame(frames).drop_duplicates(subset=["id"]).copy()
    # Mid-exposure UTC -> BJD_TDB (geocentric approx is < 0.02s vs site, fine for scouting)
    t_utc = Time(df["DATE_OBS"].tolist(), format="isot", scale="utc") + (
        df["EXPTIME"].to_numpy(float) / 2.0
    ) * u.s
    sky = coord.SkyCoord(row.ra * u.deg, row.dec * u.deg, frame="icrs")
    ltt = t_utc.light_travel_time(sky, location=coord.EarthLocation.from_geocentric(0, 0, 0, unit=u.m))
    bjd = (t_utc.tdb + ltt).jd
    P = float(row.pl_orbper)
    T0 = float(row.pl_tranmid)
    dur_d = float(row.pl_trandur) / 24.0
    dt = ((bjd - T0 + 0.5 * P) % P) - 0.5 * P
    df["bjd"] = bjd
    df["dt_hr"] = dt * 24.0
    df["in_core"] = np.abs(dt) < 0.35 * dur_d
    df["out_strict"] = np.abs(dt) > 0.75 * dur_d
    df["year"] = df["DAY_OBS"].str[:4]

    hits = []
    for (inst, filt), g in df.groupby(["INSTRUME", "FILTER"]):
        in_g = g[g["in_core"]]
        out_g = g[g["out_strict"]]
        if len(in_g) == 0:
            continue
        in_days = set(in_g["DAY_OBS"])
        out_other = out_g[~out_g["DAY_OBS"].isin(in_days)]
        out_same = out_g[out_g["DAY_OBS"].isin(in_days)]
        # Best single in-transit night
        best_day, best_in_n = Counter(in_g["DAY_OBS"]).most_common(1)[0]
        out_not_best = out_g[out_g["DAY_OBS"] != best_day]
        exps = Counter(in_g[in_g["DAY_OBS"] == best_day]["EXPTIME"]).most_common(2)
        out_exps = Counter(out_not_best["EXPTIME"]).most_common(2)
        hits.append(
            dict(
                planet=row.pl_name,
                G=round(float(row.sy_gaiamag), 2),
                dep_pct=round(float(row.dep_pct), 2),
                ttv=int(row.ttv_flag) if pd.notna(row.ttv_flag) else 0,
                inst=inst,
                filt=filt,
                n_tot=len(g),
                n_days=g["DAY_OBS"].nunique(),
                best_in_day=best_day,
                best_in_n=best_in_n,
                out_other_days=out_not_best["DAY_OBS"].nunique(),
                out_other_n=len(out_not_best),
                out_same_n=len(out_same),
                in_exps=exps,
                out_exps=out_exps,
                years=sorted(set(g["year"])),
            )
        )
    return hits


def main():
    cands = load_candidates()
    stats = {"requests": 0, "bytes": 0}
    all_hits = []
    for row in cands.itertuples():
        frames = query_lco_1m(row.ra, row.dec, max_pages=3, telid="1m0a", stats=stats)
        hits = compute_phase_summary(row, frames)
        inst_c = Counter(f["INSTRUME"] for f in frames).most_common(3)
        print(
            f"{row.pl_name:11s} G={row.sy_gaiamag:5.2f} dep={row.dep_pct:4.2f}% "
            f"1m0a={len(frames):3d} top_inst={inst_c} hits={len(hits)}",
            flush=True,
        )
        for h in hits:
            if h["best_in_n"] >= 5 and (h["out_other_n"] >= 5 or h["out_same_n"] >= 5):
                print("   HIT:", h, flush=True)
        all_hits.extend(hits)

    out_path = Path("lcopos/results/scout_summary.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps({"stats": stats, "hits": all_hits}, indent=2))
    print(f"Done. requests={stats['requests']} bytes={stats['bytes']} hits={len(all_hits)}")


if __name__ == "__main__":
    main()
