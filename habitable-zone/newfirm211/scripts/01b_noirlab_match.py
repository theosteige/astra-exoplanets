"""
Step 1b: Query NOIRLab Astro Data Archive for exact 2015-03-09 NEWFIRM 2015A-0048 files
(caldat 2015-03-08..2015-03-09) and cross-match 1-to-1 with CADC NOAO 465 rows.
Also test NOIRLab's metadata/FITS header API (zero pixels downloaded!).
"""
from __future__ import annotations

import json
import re
from collections import Counter
from pathlib import Path
import sys
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import net_guard

OUT_DIR = Path("newfirm211/raw_meta")
TARGET_RA = 130.146463
TARGET_DEC = 18.796941


def summarize_cadc():
    df = pd.read_csv(OUT_DIR / "01_cadc_noao_newfirm.csv")
    df["code"] = df["productID"].str.extract(r"k4n_\d+_\d+_([a-z]+)_")
    df["tstamp"] = df["productID"].str.extract(r"(k4n_\d+_\d+)_")
    print("=== CADC NOAO 465 rows breakdown by (band, code) ===")
    grp = df.groupby(["energy_bandpassName", "code"]).agg(
        n=("productID", "count"),
        n_ts=("tstamp", "nunique"),
        mjd_min=("time_bounds_lower", "min"),
        mjd_max=("time_bounds_upper", "max"),
    )
    print(grp.to_string())
    # Check unique timestamps per band
    print("\nUnique timestamps per band:")
    for band, sub in df.groupby("energy_bandpassName"):
        ts = sorted(sub["tstamp"].dropna().unique())
        print(f"  {band}: {len(ts)} unique -> {ts[:5]} ... {ts[-3:]}")
    return df


def query_noirlab_night():
    url = "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000&format=json"
    payload = {
        "outfields": [
            "md5sum",
            "archive_filename",
            "original_filename",
            "proposal",
            "instrument",
            "proc_type",
            "prod_type",
            "obs_type",
            "ifilter",
            "exposure",
            "caldat",
            "dateobs_min",
            "dateobs_max",
            "ra_min",
            "ra_max",
            "dec_min",
            "dec_max",
            "filesize",
            "seeing",
            "depth",
            "url",
            "release_date",
        ],
        "search": [
            ["proposal", "2015A-0048"],
            ["instrument", "newfirm"],
            ["caldat", "2015-03-08", "2015-03-09"],
        ],
    }
    status, content, sha = net_guard.request_bytes(
        url,
        method="POST",
        json_body=payload,
        note="noirlab_2015A-0048_caldat_2015-03-08_09",
    )
    data = json.loads(content.decode("utf-8"))
    rows = data[1:] if isinstance(data, list) and len(data) > 1 else []
    print(f"\nNOIRLab caldat 2015-03-08..09 rows: {len(rows)} (sha={sha[:12]})")
    (OUT_DIR / "01b_noirlab_night_all.json").write_text(json.dumps(rows, indent=2) + "\n")

    # Match against CADC timestamps AND spatial box
    cadc_df = pd.read_csv(OUT_DIR / "01_cadc_noao_newfirm.csv")
    cadc_ts = set(cadc_df["productID"].str.extract(r"(k4n_\d+_\d+)_")[0].dropna())
    matched = []
    for r in rows:
        af = r.get("archive_filename") or ""
        m = re.search(r"(k4n_\d+_\d+)", af)
        in_cadc_ts = (m.group(1) in cadc_ts) if m else False
        in_box = False
        try:
            rmin, rmax = float(r["ra_min"]), float(r["ra_max"])
            dmin, dmax = float(r["dec_min"]), float(r["dec_max"])
            if (rmin - 0.05 <= TARGET_RA <= rmax + 0.05) and (dmin - 0.05 <= TARGET_DEC <= dmax + 0.05):
                in_box = True
        except (TypeError, ValueError):
            pass
        if in_cadc_ts or in_box:
            r["_in_cadc_ts"] = in_cadc_ts
            r["_in_box"] = in_box
            matched.append(r)

    print(f"Matched to EPIC 211904757 (CADC ts OR bbox): {len(matched)}")
    (OUT_DIR / "01b_noirlab_target_matched.json").write_text(json.dumps(matched, indent=2) + "\n")

    c = Counter((r.get("proc_type"), r.get("prod_type"), r.get("ifilter")) for r in matched)
    print("\nNOIRLab target-matched breakdown (proc_type, prod_type, ifilter):")
    for k, v in sorted(c.items()):
        sub = [r for r in matched if (r.get("proc_type"), r.get("prod_type"), r.get("ifilter")) == k]
        tot_mb = sum((r.get("filesize") or 0) for r in sub) / 1e6
        exps = sorted(set(r.get("exposure") for r in sub))
        seeings = [r.get("seeing") for r in sub if r.get("seeing") is not None]
        s_str = f"{min(seeings):.2f}..{max(seeings):.2f}" if seeings else "None"
        print(f"  {k}: n={v}, total={tot_mb:.1f} MB, exp={exps}, seeing={s_str}")
    if matched:
        print("\nSample matched row:")
        print(json.dumps(matched[0], indent=2))
    return matched


if __name__ == "__main__":
    summarize_cadc()
    query_noirlab_night()
