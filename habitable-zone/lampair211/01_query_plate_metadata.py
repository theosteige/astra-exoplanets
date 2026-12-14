"""Step 1: Query LAMOST DR12 metadata for the 4 exact target plates (non-target stars only).

Strictly queries ONLY the 4 already-known (planid, lmjd) plates of EPIC 211904757
with NO time search, NO target access, and strict exclusion of any source within
360 arcsec of EPIC 211904757 (or matching its UID/OBSIDs).
Selects only non-RV metadata columns for unbiased calibrator identification.
All outputs written exclusively inside ./lampair211/.
"""
import hashlib
import json
import math
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests

OUT_DIR = Path("lampair211")
CACHE_DIR = OUT_DIR / "cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

LAMOST_TAP = "https://www.lamost.org/dr12/v2.0/voservice/tap/sync"

# Target coordinates and IDs (read-only reference for strict 360 arcsec exclusion)
TARGET_RA = 130.14671082072243
TARGET_DEC = 18.796492301973693
TARGET_UID = "G16333774512303"
TARGET_OBSIDS = {627806052, 714406052, 980002189, 995602189}
EXCLUSION_ARCSEC = 360.0

PLATES = [
    ("P1", "KII083141N185915B01", 58124, 6, 52),
    ("P2", "KII083141N185915B03", 58494, 6, 52),
    ("P3", "HD084620N203659B03", 59617, 2, 189),
    ("P4", "HD084620N203659B02", 59647, 2, 189),
]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def angsep_arcsec(ra1_deg, dec1_deg, ra2_deg, dec2_deg):
    r1 = np.deg2rad(ra1_deg)
    d1 = np.deg2rad(dec1_deg)
    r2 = np.deg2rad(ra2_deg)
    d2 = np.deg2rad(dec2_deg)
    sin_d = np.sin(0.5 * (d2 - d1))
    sin_r = np.sin(0.5 * (r2 - r1))
    a = sin_d**2 + np.cos(d1) * np.cos(d2) * sin_r**2
    return np.rad2deg(2.0 * np.arcsin(np.minimum(1.0, np.sqrt(a)))) * 3600.0


def parse_votable(xml_bytes: bytes) -> pd.DataFrame:
    root = ET.fromstring(xml_bytes)
    tab = root.find(".//{*}TABLE")
    if tab is None:
        raise RuntimeError("No TABLE element in VOTable response")
    fields = [f.get("name") for f in tab.findall("{*}FIELD")]
    rows = []
    for tr in tab.findall(".//{*}TR"):
        rows.append([td.text if td.text is not None else "" for td in tr.findall("{*}TD")])
    return pd.DataFrame(rows, columns=fields)


def run_tap_query(label: str, adql: str, session: requests.Session) -> tuple[pd.DataFrame, dict]:
    params = {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "votable",
        "QUERY": adql,
    }
    t0 = datetime.now(timezone.utc).isoformat()
    resp = session.get(LAMOST_TAP, params=params, timeout=120)
    resp.raise_for_status()
    raw = resp.content
    t1 = datetime.now(timezone.utc).isoformat()
    df = parse_votable(raw)
    receipt = {
        "label": label,
        "portal": "LAMOST DR12 v2.0 TAP",
        "endpoint": LAMOST_TAP,
        "adql": adql,
        "http_status": resp.status_code,
        "bytes": len(raw),
        "sha256_raw": sha256_bytes(raw),
        "rows_returned": len(df),
        "utc_start": t0,
        "utc_end": t1,
    }
    return df, receipt


def main():
    plate_cond = " OR ".join(
        f"(planid='{pid}' AND lmjd={lmjd})" for _, pid, lmjd, _, _ in PLATES
    )
    # Conservative ADQL box exclusion (0.11 deg in dec, 0.12 deg in ra) + exact 360" check in Python
    excl_adql = (
        f"NOT (ra BETWEEN {TARGET_RA - 0.12:.6f} AND {TARGET_RA + 0.12:.6f} "
        f"AND dec BETWEEN {TARGET_DEC - 0.11:.6f} AND {TARGET_DEC + 0.11:.6f})"
    )

    # Query 1: All stars on the 4 plates (non-RV metadata ONLY; no z or z_err)
    q_cat = (
        "SELECT obsid, uid, planid, lmjd, mjd, spid, fiberid, ra, dec, "
        "snrg, snrr, snri, snrz, class, subclass, fibermask, fibertype, "
        "gaia_g_mean_mag, mag_ps_g, mag_ps_r, mag_ps_i, mag_ps_z "
        'FROM "public".catalogue '
        f"WHERE ({plate_cond}) AND class='STAR' AND fibermask=0 AND fibertype='Obj' AND ({excl_adql})"
    )

    # Query 2: M-dwarf catalog metadata on the 4 plates (non-RV metadata ONLY)
    q_mst = (
        "SELECT obsid, uid, planid, lmjd, spid, fiberid, ra, dec, "
        "subclass, snrg, snrr, snri, snrz, teff, logg, m_h, ewha, tio5, cah2, cah3, na, zeta "
        'FROM "public".mstellar '
        f"WHERE ({plate_cond}) AND ({excl_adql})"
    )

    receipts = []
    with requests.Session() as sess:
        sess.headers["User-Agent"] = "lampair211-calibrator/1.0 (scientific-research)"
        print("Querying LAMOST DR12 public.catalogue for 4 plates...", flush=True)
        df_cat, rec_cat = run_tap_query("four_plates_catalogue_meta", q_cat, sess)
        receipts.append(rec_cat)
        time.sleep(1.2)

        print("Querying LAMOST DR12 public.mstellar for 4 plates...", flush=True)
        df_mst, rec_mst = run_tap_query("four_plates_mstellar_meta", q_mst, sess)
        receipts.append(rec_mst)

    # Type coercion & strict exclusion check
    num_cat = ["obsid", "lmjd", "mjd", "spid", "fiberid", "ra", "dec",
               "snrg", "snrr", "snri", "snrz", "fibermask",
               "gaia_g_mean_mag", "mag_ps_g", "mag_ps_r", "mag_ps_i", "mag_ps_z"]
    for c in num_cat:
        df_cat[c] = pd.to_numeric(df_cat[c], errors="coerce")
    df_cat["sep_arcsec"] = angsep_arcsec(TARGET_RA, TARGET_DEC, df_cat["ra"], df_cat["dec"])
    assert (df_cat["sep_arcsec"] > EXCLUSION_ARCSEC).all(), "Target proximity violation!"
    assert not df_cat["obsid"].isin(TARGET_OBSIDS).any(), "Target OBSID leaked!"
    assert not (df_cat["uid"] == TARGET_UID).any(), "Target UID leaked!"

    num_mst = ["obsid", "lmjd", "spid", "fiberid", "ra", "dec",
               "snrg", "snrr", "snri", "snrz", "teff", "logg", "m_h",
               "ewha", "tio5", "cah2", "cah3", "na", "zeta"]
    for c in num_mst:
        df_mst[c] = pd.to_numeric(df_mst[c], errors="coerce")
    df_mst["sep_arcsec"] = angsep_arcsec(TARGET_RA, TARGET_DEC, df_mst["ra"], df_mst["dec"])
    assert (df_mst["sep_arcsec"] > EXCLUSION_ARCSEC).all(), "Target proximity violation in mstellar!"
    assert not df_mst["obsid"].isin(TARGET_OBSIDS).any(), "Target OBSID leaked in mstellar!"
    assert not (df_mst["uid"] == TARGET_UID).any(), "Target UID leaked in mstellar!"

    # Map plate tag
    pmap = {(pid, lmjd): tag for tag, pid, lmjd, _, _ in PLATES}
    df_cat["plate_tag"] = [pmap[(p, int(l))] for p, l in zip(df_cat["planid"], df_cat["lmjd"])]
    df_mst["plate_tag"] = [pmap[(p, int(l))] for p, l in zip(df_mst["planid"], df_mst["lmjd"])]

    # Save tables
    cat_path = CACHE_DIR / "four_plates_catalogue_meta.csv.gz"
    mst_path = CACHE_DIR / "four_plates_mstellar_meta.csv.gz"
    df_cat.to_csv(cat_path, index=False, compression="gzip")
    df_mst.to_csv(mst_path, index=False, compression="gzip")

    rec_path = CACHE_DIR / "metadata_query_receipts.json"
    rec_path.write_text(json.dumps({
        "exclusion_arcsec": EXCLUSION_ARCSEC,
        "min_sep_cat_arcsec": float(df_cat["sep_arcsec"].min()),
        "min_sep_mst_arcsec": float(df_mst["sep_arcsec"].min()) if len(df_mst) else None,
        "plates": [{"tag": t, "planid": p, "lmjd": l, "target_spid": s, "target_fiberid": f}
                   for t, p, l, s, f in PLATES],
        "receipts": receipts,
    }, indent=2) + "\n")

    # Summary printout
    print(f"\nCatalogue rows: {len(df_cat)}, min sep = {df_cat['sep_arcsec'].min():.1f} arcsec")
    print(df_cat.groupby("plate_tag").size())
    print("\nM-stellar rows:", len(df_mst))
    print(df_mst.groupby("plate_tag").size())

    # Analyze repeat overlaps by uid across the 4 plates!
    piv = df_cat.pivot_table(index="uid", columns="plate_tag", values="obsid", aggfunc="count", fill_value=0)
    for tag in ["P1", "P2", "P3", "P4"]:
        if tag not in piv.columns:
            piv[tag] = 0
    piv = piv[["P1", "P2", "P3", "P4"]]
    has = (piv > 0).astype(int)
    patterns = has.groupby(["P1", "P2", "P3", "P4"]).size().sort_values(ascending=False)
    print("\n=== Repeat UID plate-presence patterns (ALL STARS) ===")
    print(patterns)

    # Same for dM / M dwarfs (subclass starting with dM or M, excluding gM giants)
    dm = df_cat[df_cat["subclass"].astype(str).str.startswith("dM")].copy()
    print(f"\ndM rows total: {len(dm)}, subclasses: {dm['subclass'].value_counts().head(10).to_dict()}")
    piv_dm = dm.pivot_table(index="uid", columns="plate_tag", values="obsid", aggfunc="count", fill_value=0)
    for tag in ["P1", "P2", "P3", "P4"]:
        if tag not in piv_dm.columns:
            piv_dm[tag] = 0
    piv_dm = piv_dm[["P1", "P2", "P3", "P4"]]
    has_dm = (piv_dm > 0).astype(int)
    print("\n=== Repeat UID plate-presence patterns (dM DWARFS ONLY) ===")
    print(has_dm.groupby(["P1", "P2", "P3", "P4"]).size().sort_values(ascending=False))

    # Check exact same-spectrograph repeats for P1-P2 (SPID=6) and P3-P4 (SPID=2)
    p1 = df_cat[df_cat["plate_tag"] == "P1"]
    p2 = df_cat[df_cat["plate_tag"] == "P2"]
    m12 = p1.merge(p2, on="uid", suffixes=("_1", "_2"))
    m12_sp6 = m12[(m12["spid_1"] == 6) & (m12["spid_2"] == 6)]
    m12_samefib = m12_sp6[m12_sp6["fiberid_1"] == m12_sp6["fiberid_2"]]
    print(f"\nP1-P2 repeats: total={len(m12)}, both SPID=6: {len(m12_sp6)}, same fiber on SPID=6: {len(m12_samefib)}")
    print("  P1-P2 SPID=6 subclasses:", m12_sp6["subclass_1"].str[:2].value_counts().head(8).to_dict())
    print("  P1-P2 SPID=6 high-SNR (snri>=40 both):", len(m12_sp6[(m12_sp6["snri_1"] >= 40) & (m12_sp6["snri_2"] >= 40)]))

    p3 = df_cat[df_cat["plate_tag"] == "P3"]
    p4 = df_cat[df_cat["plate_tag"] == "P4"]
    m34 = p3.merge(p4, on="uid", suffixes=("_3", "_4"))
    m34_sp2 = m34[(m34["spid_3"] == 2) & (m34["spid_4"] == 2)]
    m34_samefib = m34_sp2[m34_sp2["fiberid_3"] == m34_sp2["fiberid_4"]]
    print(f"\nP3-P4 repeats: total={len(m34)}, both SPID=2: {len(m34_sp2)}, same fiber on SPID=2: {len(m34_samefib)}")
    print("  P3-P4 SPID=2 subclasses:", m34_sp2["subclass_3"].str[:2].value_counts().head(8).to_dict())
    print("  P3-P4 SPID=2 high-SNR (snri>=40 both):", len(m34_sp2[(m34_sp2["snri_3"] >= 40) & (m34_sp2["snri_4"] >= 40)]))

    # Check 4-plate and 3-plate repeats (with high SNR)
    n4_uids = has[(has["P1"] == 1) & (has["P2"] == 1) & (has["P3"] == 1) & (has["P4"] == 1)].index
    sub4 = df_cat[df_cat["uid"].isin(n4_uids)]
    print(f"\n4-plate repeat stars: {len(n4_uids)} unique UIDs")
    if len(n4_uids) > 0:
        g4 = sub4.groupby("uid").agg(
            sub=("subclass", "first"),
            min_snri=("snri", "min"),
            spids=("spid", lambda s: sorted(set(s))),
        ).sort_values("min_snri", ascending=False)
        print(g4.head(25).to_string())

    # Check KII-HD cross-plate overlaps (at least one of P1/P2 AND at least one of P3/P4)
    cross_uids = has[((has["P1"] == 1) | (has["P2"] == 1)) & ((has["P3"] == 1) | (has["P4"] == 1))].index
    sub_cross = df_cat[df_cat["uid"].isin(cross_uids)]
    print(f"\nCross-field (KII & HD) repeat stars: {len(cross_uids)} unique UIDs")
    g_cross = sub_cross.groupby("uid").agg(
        n_plates=("plate_tag", "nunique"),
        plates=("plate_tag", lambda s: ",".join(sorted(set(s)))),
        sub=("subclass", "first"),
        min_snri=("snri", "min"),
        spids=("spid", lambda s: sorted(set(s))),
    )
    print("  Cross-field subclasses (min_snri>=40):", g_cross[g_cross["min_snri"] >= 40]["sub"].str[:2].value_counts().to_dict())
    print("  Cross-field dM stars:", len(g_cross[g_cross["sub"].astype(str).str.startswith("dM")]))


if __name__ == "__main__":
    main()
