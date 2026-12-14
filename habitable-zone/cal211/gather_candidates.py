#!/usr/bin/env python3
"""
Step 2: Gather independent peer-reviewed ground-based speckle/AO close binaries
(sep 0.035-0.68 arcsec, ideally measured 2014-2020) from VizieR (CfA mirror)
and cross-match them in a single batched TAP upload against gaiadr4.gaia_source
+ gaiadr4.all_source_flags (static catalog metadata only; NO time series,
NO EPIC 211904757 measurements).
"""
import csv
import datetime
import hashlib
import io
import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.vizier import Vizier

OUT_ROOT = Path(__file__).resolve().parent
CAT_DIR = OUT_ROOT / "catalogs"
CAT_DIR.mkdir(parents=True, exist_ok=True)

FORBIDDEN_SIDS = {660995883467817472}  # EPIC 211904757 (strictly excluded)


def ffloat(val):
    try:
        if val is None or np.ma.is_masked(val):
            return np.nan
        s = str(val).strip()
        if s in ("", "--", "nan", "NaN"):
            return np.nan
        return float(s)
    except Exception:
        return np.nan


def parse_date_to_yr(s):
    if s is None or np.ma.is_masked(s):
        return np.nan
    s = str(s).strip()
    if not s or s == "--":
        return np.nan
    # YYYY-MM-DD
    if len(s) >= 10 and s[4] == "-" and s[7] == "-":
        try:
            y = int(s[0:4])
            m = int(s[5:7])
            d = int(s[8:10])
            dt = datetime.date(y, m, d)
            yr0 = datetime.date(y, 1, 1)
            yr1 = datetime.date(y + 1, 1, 1)
            return y + (dt - yr0).days / (yr1 - yr0).days
        except Exception:
            return np.nan
    val = ffloat(s)
    if np.isnan(val):
        return np.nan
    if val < 100.0:
        # 2-digit year like 18.5887 -> 2018.5887
        return 2000.0 + val
    if val > 50000.0:
        # MJD -> Julian year
        return 2000.0 + (val - 51544.5) / 365.25
    return val


def fetch_table(v: Vizier, tid: str):
    time.sleep(0.25)
    res = v.get_catalogs(tid)
    if not res:
        return None
    return res[0]


def main():
    v = Vizier(vizier_server="vizier.cfa.harvard.edu", columns=["*"], row_limit=-1)
    rows = []
    survey_stats = {}

    def add_row(
        survey, bibcode, target_name, ra, dec, epoch_yr, inst_band,
        sep, e_sep, pa, e_pa, dmag, e_dmag, l_dmag="", gaia_hint="", notes=""
    ):
        if np.isnan(ra) or np.isnan(dec) or np.isnan(sep) or np.isnan(pa):
            return
        if not (0.035 <= sep <= 0.68):
            return
        rows.append(
            {
                "survey": survey,
                "bibcode": bibcode,
                "target_name": str(target_name).strip(),
                "ra_deg": float(ra),
                "dec_deg": float(dec),
                "epoch_yr": float(epoch_yr) if not np.isnan(epoch_yr) else np.nan,
                "band": str(inst_band).strip(),
                "sep_arcsec": float(sep),
                "e_sep_arcsec": float(e_sep) if not np.isnan(e_sep) else np.nan,
                "pa_deg": float(pa) % 360.0,
                "e_pa_deg": float(e_pa) if not np.isnan(e_pa) else np.nan,
                "dmag": float(dmag) if not np.isnan(dmag) else np.nan,
                "e_dmag": float(e_dmag) if not np.isnan(e_dmag) else np.nan,
                "l_dmag": str(l_dmag).strip(),
                "gaia_hint": str(gaia_hint).strip(),
                "notes": str(notes).strip(),
            }
        )

    # 1. Clark+ 2024 POKEMON M dwarfs (J/AJ/167/56, erratum 2024AJ....168..229C)
    print("Fetching J/AJ/167/56 (Clark+ 2024 POKEMON)...", flush=True)
    t1 = fetch_table(v, "J/AJ/167/56/table1")
    t4 = fetch_table(v, "J/AJ/167/56/table4")
    c_map = {}
    for r in t1:
        c_map[str(r["Name"]).strip()] = (
            ffloat(r["_RA"]), ffloat(r["_DE"]), str(r["Gaia"]).strip(), ffloat(r["Gmag"])
        )
    n0 = len(rows)
    for r in t4:
        nm = str(r["Name"]).strip()
        if nm not in c_map:
            continue
        ra, dec, gh, gmag = c_map[nm]
        ep = parse_date_to_yr(r["Epoch"])
        flt = f"{str(r['Filt']).strip()}nm"
        add_row(
            "Clark2024_POKEMON", "2024AJ....167...56C", nm, ra, dec, ep, f"Speckle_{flt}",
            ffloat(r["Sep1"]), np.nan, ffloat(r["PA1"]), np.nan,
            ffloat(r["Dmag1"]), np.nan, str(r["l_Dmag1"]), gh, f"WDS={r['WDS']}"
        )
        if not np.isnan(ffloat(r["Sep2"])):
            add_row(
                "Clark2024_POKEMON", "2024AJ....167...56C", nm + "_C", ra, dec, ep, f"Speckle_{flt}",
                ffloat(r["Sep2"]), np.nan, ffloat(r["PA2"]), np.nan,
                ffloat(r["Dmag2"]), np.nan, str(r["l_Dmag2"]), gh, f"WDS={r['WDS']} comp2"
            )
    survey_stats["J/AJ/167/56"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows in sep range", flush=True)

    # 2. Vrijmoet+ 2022 SOAR M dwarfs (J/AJ/163/178)
    print("Fetching J/AJ/163/178 (Vrijmoet+ 2022 SOAR M dwarfs)...", flush=True)
    t1 = fetch_table(v, "J/AJ/163/178/table1")
    t2 = fetch_table(v, "J/AJ/163/178/table2")
    v_map = {}
    for r in t1:
        wds = str(r["WDS"]).strip()
        try:
            sc = SkyCoord(f"{r['RAJ2000']} {r['DEJ2000']}", unit=(u.hourangle, u.deg))
            v_map[wds] = (sc.ra.deg, sc.dec.deg, str(r["Name"]).strip())
        except Exception:
            pass
    n0 = len(rows)
    for r in t2:
        wds = str(r["WDS"]).strip()
        if wds not in v_map:
            continue
        ra, dec, nm = v_map[wds]
        add_row(
            "Vrijmoet2022_SOAR", "2022AJ....163..178V", f"{nm} (WDS {wds})", ra, dec,
            parse_date_to_yr(r["Obs.Y"]), "SOAR_I_824nm",
            ffloat(r["Sep"]), np.nan, ffloat(r["PA"]), np.nan,
            ffloat(r["Dmag"]), np.nan, "", "", f"Flags={r['Flags']}"
        )
    survey_stats["J/AJ/163/178"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows in sep range", flush=True)

    # 3. Lamman+ 2020 Robo-AO M dwarfs (J/AJ/159/139)
    print("Fetching J/AJ/159/139 (Lamman+ 2020 Robo-AO M dwarfs)...", flush=True)
    t5 = fetch_table(v, "J/AJ/159/139/table5")
    l_map = {}
    for r in t5:
        l_map[str(r["LSPM"]).strip()] = (
            ffloat(r["_RA"]), ffloat(r["_DE"]), parse_date_to_yr(r["Obs"]), str(r["Gaia"]).strip()
        )
    n0 = len(rows)
    for tname in ("J/AJ/159/139/table3", "J/AJ/159/139/table4"):
        tt = fetch_table(v, tname)
        for r in tt:
            lspm = str(r["LSPM"]).strip()
            if lspm not in l_map:
                continue
            ra, dec, ep, gh = l_map[lspm]
            add_row(
                "Lamman2020_RoboAO", "2020AJ....159..139L", f"LSPM {lspm}", ra, dec, ep, "RoboAO_i",
                ffloat(r["Sep"]), ffloat(r["e_Sep"]), ffloat(r["PA"]), ffloat(r["e_PA"]),
                ffloat(r["Dmag"]), ffloat(r["e_Dmag"]), "", gh, f"Sig={r['Sig']} WDS={r['WDS']}"
            )
    survey_stats["J/AJ/159/139"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows in sep range", flush=True)

    # 4. Colton+ 2021 KOI optical speckle (J/AJ/161/21)
    print("Fetching J/AJ/161/21 (Colton+ 2021 KOI speckle)...", flush=True)
    t1 = fetch_table(v, "J/AJ/161/21/table1")
    n0 = len(rows)
    for r in t1:
        add_row(
            "Colton2021_KOI", "2021AJ....161...21C", f"KOI-{r['KOI']}{r['Comp']}",
            ffloat(r["_RA"]), ffloat(r["_DE"]), parse_date_to_yr(r["Date"]),
            f"Speckle_{r['lambda']}nm",
            ffloat(r["Sep"]), np.nan, ffloat(r["PA"]), np.nan,
            ffloat(r["dmag"]), np.nan, str(r["l_dmag"]), "", f"WDS={r['WDS']} Notes={r['Notes']}"
        )
    survey_stats["J/AJ/161/21"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows in sep range", flush=True)

    # 5. Furlan+ 2017 KFOP (J/AJ/153/71) + Kraus+ 2016 (J/AJ/152/8) + Ziegler+ 2017 (J/AJ/153/66) + Baranec+ 2016 (J/AJ/152/18)
    print("Fetching J/AJ/153/71 (Furlan+ 2017 KFOP)...", flush=True)
    ft2 = fetch_table(v, "J/AJ/153/71/table2")
    ft8 = fetch_table(v, "J/AJ/153/71/table8")
    koi_coords = {}
    for r in ft2:
        koi_coords[int(r["KOI"])] = (ffloat(r["_RA"]), ffloat(r["_DE"]), ffloat(r["Kpmag"]))
    n0 = len(rows)
    for r in ft8:
        koi = int(r["KOI"])
        if koi not in koi_coords:
            continue
        ra, dec, kpmag = koi_coords[koi]
        # Prefer optical bands first, record all available optical/NIR
        for col, bname in [
            ("D692nm", "DSSI_692nm"), ("D880nm", "DSSI_880nm"), ("D562nm", "DSSI_562nm"),
            ("DLP600", "RoboAO_LP600"), ("Dimag", "AO_i"), ("DF775W", "HST_F775W"),
            ("DF555W", "HST_F555W"), ("DJmag", "AO_J"), ("DKmag", "AO_K"),
        ]:
            dm = ffloat(r[col])
            if not np.isnan(dm):
                add_row(
                    "Furlan2017_KFOP", "2017AJ....153...71F", f"KOI-{koi}{r['m_KOI']}",
                    ra, dec, np.nan, bname,
                    ffloat(r["Sep"]), np.nan, ffloat(r["PA"]), np.nan,
                    dm, np.nan, "", "", f"Nobs={r['Nobs']} Kp={kpmag}"
                )
    survey_stats["J/AJ/153/71"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows in sep range", flush=True)

    print("Fetching J/AJ/152/8/companions (Kraus+ 2016 Keck/NIRC2 KOI)...", flush=True)
    kt = fetch_table(v, "J/AJ/152/8/companions")
    n0 = len(rows)
    for r in kt:
        koi = int(r["KOI"])
        if koi not in koi_coords:
            continue
        ra, dec, kpmag = koi_coords[koi]
        add_row(
            "Kraus2016_NIRC2", "2016AJ....152....8K", f"KOI-{koi}{r['m_KOI']}",
            ra, dec, parse_date_to_yr(r["MJD"]), f"NIRC2_{r['Flt']}",
            ffloat(r["Sep"]) / 1000.0 if ffloat(r["Sep"]) > 20.0 else ffloat(r["Sep"]),
            ffloat(r["e_Sep"]) / 1000.0 if ffloat(r["Sep"]) > 20.0 else ffloat(r["e_Sep"]),
            ffloat(r["PA"]), ffloat(r["e_PA"]),
            ffloat(r["dmag"]), ffloat(r["e_dmag"]), "", "", f"Gr={r['Gr']} Type={r['Type']}"
        )
    survey_stats["J/AJ/152/8"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows in sep range", flush=True)

    print("Fetching J/AJ/153/66/table4 (Ziegler+ 2017 Robo-AO Kepler III)...", flush=True)
    zt = fetch_table(v, "J/AJ/153/66/table4")
    n0 = len(rows)
    for r in zt:
        add_row(
            "Ziegler2017_RoboAO", "2017AJ....153...66Z", f"KOI-{r['KOI']}",
            ffloat(r["_RA"]), ffloat(r["_DE"]), parse_date_to_yr(r["Date"]),
            f"RoboAO_{r['Filter']}",
            ffloat(r["Sep"]), ffloat(r["e_Sep"]), ffloat(r["PA"]), ffloat(r["e_PA"]),
            ffloat(r["Dmag"]), ffloat(r["e_Dmag"]), "", "", f"Sig={r['Signi']} SpT={r['SpType']}"
        )
    survey_stats["J/AJ/153/66"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows in sep range", flush=True)

    print("Fetching J/AJ/152/18/table2 & table4 (Baranec+ 2016)...", flush=True)
    n0 = len(rows)
    for tname, pfx in [("J/AJ/152/18/table2", "RoboAO"), ("J/AJ/152/18/table4", "NIRC2")]:
        bt = fetch_table(v, tname)
        for r in bt:
            add_row(
                f"Baranec2016_{pfx}", "2016AJ....152...18B", f"KOI-{r['KOI']}",
                ffloat(r["_RA"]), ffloat(r["_DE"]), parse_date_to_yr(r["Date"]),
                f"{pfx}_{r['Flt']}",
                ffloat(r["Sep"]), ffloat(r["e_Sep"]), ffloat(r["PA"]), ffloat(r["e_PA"]),
                ffloat(r["dmag"]), ffloat(r["e_dmag"]), "", "", ""
            )
    survey_stats["J/AJ/152/18"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows in sep range", flush=True)

    # 6. Ziegler+ 2020 & 2021 SOAR TESS (J/AJ/159/19 & J/AJ/162/192)
    print("Fetching J/AJ/159/19/table6 & J/AJ/162/192/table1 (Ziegler+ 2020/2021 SOAR TESS)...", flush=True)
    n0 = len(rows)
    t6 = fetch_table(v, "J/AJ/159/19/table6")
    for r in t6:
        sep = ffloat(r["rho"])
        er = ffloat(r["radrho"])
        et = ffloat(r["tanrho"])
        e_pa = (et / (sep * 1000.0)) * (180.0 / math.pi) if (not np.isnan(et) and not np.isnan(sep) and sep > 0) else np.nan
        add_row(
            "Ziegler2020_SOAR_TESS", "2020AJ....159...19Z", f"TOI-{r['TOI']} TIC-{r['TIC']}",
            ffloat(r["RAJ2000"]), ffloat(r["DEJ2000"]), parse_date_to_yr(r["Year"]),
            f"SOAR_{r['Filt']}",
            sep, er / 1000.0 if not np.isnan(er) else np.nan,
            ffloat(r["theta"]), e_pa,
            ffloat(r["Dmag"]), np.nan, "", "", f"Flag={r['Flag']}"
        )
    survey_stats["J/AJ/159/19"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows (Ziegler 2020)", flush=True)

    n0 = len(rows)
    t1z = fetch_table(v, "J/AJ/162/192/table1")
    for r in t1z:
        sep = ffloat(r["Sep"])
        er = ffloat(r["ERad"])
        et = ffloat(r["ETan"])
        e_pa = (et / (sep * 1000.0)) * (180.0 / math.pi) if (not np.isnan(et) and not np.isnan(sep) and sep > 0) else np.nan
        add_row(
            "Ziegler2021_SOAR_TESS", "2021AJ....162..192Z", f"TOI-{r['TOI']} TIC-{r['TIC']}",
            ffloat(r["RAJ2000"]), ffloat(r["DEJ2000"]), parse_date_to_yr(r["Obs"]),
            f"SOAR_{r['Filt']}",
            sep, er / 1000.0 if not np.isnan(er) else np.nan,
            ffloat(r["PA"]), e_pa,
            ffloat(r["Con"]), np.nan, "", "", f"Flag={r['Flag']}"
        )
    survey_stats["J/AJ/162/192"] = len(rows) - n0
    print(f"  -> {len(rows) - n0} rows (Ziegler 2021)", flush=True)

    # 7. Howell+ 2021 & Lester+ 2021 TESS speckle (J/AJ/161/164, J/AJ/162/75)
    print("Fetching J/AJ/161/164 & J/AJ/162/75 (Howell/Lester 2021 TESS speckle)...", flush=True)
    n0 = len(rows)
    ht1 = fetch_table(v, "J/AJ/161/164/table1")
    ht2 = fetch_table(v, "J/AJ/161/164/table2")
    h_map = {}
    for r in ht1:
        obs = str(r["Obs"]).strip()
        if obs.startswith("1919-") or obs.startswith("1920-"):
            obs = "20" + obs[2:]
        h_map[str(r["TOI"]).strip()] = (ffloat(r["_RA"]), ffloat(r["_DE"]), parse_date_to_yr(obs))
    for r in ht2:
        k = str(r["TOI"]).strip()
        if k not in h_map:
            continue
        ra, dec, ep = h_map[k]
        for s_col, p_col, d_col, bname in [
            ("Sep562", "PA562", "Dmag562", "NESSI_562nm"),
            ("Sep832", "PA832", "Dmag832", "NESSI_832nm"),
        ]:
            add_row(
                "Howell2021_NESSI_TESS", "2021AJ....161..164H", k, ra, dec, ep, bname,
                ffloat(r[s_col]), np.nan, ffloat(r[p_col]), np.nan, ffloat(r[d_col]), np.nan
            )
    survey_stats["J/AJ/161/164"] = len(rows) - n0

    n0 = len(rows)
    lt1 = fetch_table(v, "J/AJ/162/75/table1")
    lt2 = fetch_table(v, "J/AJ/162/75/table2")
    l2_map = {}
    for r in lt1:
        obs = str(r["Obs"]).strip()
        if obs.startswith("1919-") or obs.startswith("1920-") or obs.startswith("1921-"):
            obs = "20" + obs[2:]
        l2_map[str(r["TOI"]).strip()] = (ffloat(r["_RA"]), ffloat(r["_DE"]), parse_date_to_yr(obs))
    for r in lt2:
        k = str(r["TOI"]).strip()
        if k not in l2_map:
            continue
        ra, dec, ep = l2_map[k]
        for s_col, p_col, d_col, bname in [
            ("rho1", "PA1", "dmag1", "Gemini_562nm"),
            ("rho2", "PA2", "dmag2", "Gemini_832nm"),
        ]:
            add_row(
                "Lester2021_Gemini_TESS", "2021AJ....162...75L", f"TOI-{k}", ra, dec, ep, bname,
                ffloat(r[s_col]), np.nan, ffloat(r[p_col]), np.nan, ffloat(r[d_col]), np.nan
            )
    survey_stats["J/AJ/162/75"] = len(rows) - n0
    print(f"  -> {survey_stats['J/AJ/161/164']} (Howell21), {survey_stats['J/AJ/162/75']} (Lester21)", flush=True)

    # 8. Tokovinin+ 2018/2020/2021 SOAR speckle (J/AJ/155/235, J/AJ/160/7, J/AJ/162/41)
    print("Fetching Tokovinin+ SOAR speckle catalogs (2018/2020/2021)...", flush=True)
    for tid, surv, bib, ep_col, sep_col, esep_col, pa_col, epa_col, dm_col, ra_col, dec_col in [
        ("J/AJ/155/235/table3", "Tokovinin2018_SOAR", "2018AJ....155..235T", "Epoch", "Sep", "e_Sep", "PA", "err", "Dmag", "_RA", "_DE"),
        ("J/AJ/160/7/table2", "Tokovinin2020_SOAR", "2020AJ....160....7T", "Epoch.Y", "Sep", "e_Sep", "PA", "err", "Delm", "RAJ2000", "DEJ2000"),
        ("J/AJ/162/41/table2", "Tokovinin2021_SOAR", "2021AJ....162...41T", "Tobs", "Sep", "e_Sep", "PA", "err", "dmag", "RAJ2000", "DEJ2000"),
    ]:
        tt = fetch_table(v, tid)
        n0 = len(rows)
        for r in tt:
            sep = ffloat(r[sep_col])
            es = ffloat(r[esep_col])
            ep_err = ffloat(r[epa_col])
            e_pa = (ep_err / (sep * 1000.0)) * (180.0 / math.pi) if (not np.isnan(ep_err) and not np.isnan(sep) and sep > 0) else np.nan
            add_row(
                surv, bib, f"WDS {r['WDS']} ({r['OName']})",
                ffloat(r[ra_col]), ffloat(r[dec_col]), parse_date_to_yr(r[ep_col]),
                f"SOAR_{r['Filt']}",
                sep, es / 1000.0 if not np.isnan(es) else np.nan,
                ffloat(r[pa_col]), e_pa, ffloat(r[dm_col]), np.nan,
                "", "", f"Ref={r['Ref']}"
            )
        survey_stats[tid] = len(rows) - n0
        print(f"  -> {len(rows) - n0} rows ({surv})", flush=True)

    # 9. Horch+ 2019/2020 (J/AJ/157/56, J/AJ/159/233)
    print("Fetching Horch+ 2019/2020 DSSI/NESSI speckle...", flush=True)
    for tid, surv, bib, dm_col, ldm_col in [
        ("J/AJ/157/56/table2", "Horch2019_DSSI", "2019AJ....157...56H", "Dmag", "l_Dmag"),
        ("J/AJ/159/233/table5", "Horch2020_NESSI", "2020AJ....159..233H", "dmag", "l_dmag"),
    ]:
        tt = fetch_table(v, tid)
        n0 = len(rows)
        for r in tt:
            add_row(
                surv, bib, f"WDS {r['WDS']} ({r['OName']})",
                ffloat(r["_RA"]), ffloat(r["_DE"]), parse_date_to_yr(r["Date"]),
                f"Speckle_{r['lambda']}nm",
                ffloat(r["Sep"]), np.nan, ffloat(r["PA"]), np.nan,
                ffloat(r[dm_col]), np.nan, str(r[ldm_col])
            )
        survey_stats[tid] = len(rows) - n0
        print(f"  -> {len(rows) - n0} rows ({surv})", flush=True)

    df = pd.DataFrame(rows)
    raw_csv = CAT_DIR / "ground_speckle_ao_raw.csv"
    df.to_csv(raw_csv, index=False)
    print(f"\nTotal raw ground measurements (0.035-0.68\"): {len(df)} saved to {raw_csv.name}", flush=True)

    # Deduplicate into unique sky systems (cluster within 3 arcsec)
    coords = SkyCoord(ra=df["ra_deg"].values * u.deg, dec=df["dec_deg"].values * u.deg)
    assigned = np.full(len(df), -1, dtype=int)
    cid = 0
    for i in range(len(df)):
        if assigned[i] >= 0:
            continue
        seps = coords[i].separation(coords).arcsec
        members = np.flatnonzero((seps < 3.0) & (assigned < 0))
        assigned[members] = cid
        cid += 1
    df["sys_id"] = assigned
    df.to_csv(raw_csv, index=False)

    sys_df = (
        df.groupby("sys_id", as_index=False)
        .agg(
            ra_deg=("ra_deg", "median"),
            dec_deg=("dec_deg", "median"),
            n_meas=("sep_arcsec", "count"),
            n_surveys=("survey", "nunique"),
            surveys=("survey", lambda s: ";".join(sorted(set(s)))),
            names=("target_name", lambda s: ";".join(sorted(set(s))[:3])),
            sep_med=("sep_arcsec", "median"),
            dmag_med=("dmag", "median"),
            ep_min=("epoch_yr", "min"),
            ep_max=("epoch_yr", "max"),
        )
    )
    print(f"Unique binary systems: {len(sys_df)}", flush=True)

    # Batch cross-match against gaiadr4.gaia_source + gaiadr4.all_source_flags using TAP UPLOAD
    print("Uploading unique systems to ESA Gaia DR4 TAP for batched static cross-match...", flush=True)
    # Build VOTable in memory for UPLOAD
    vot_lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">',
        '<RESOURCE><TABLE name="cand">',
        '<FIELD name="sys_id" datatype="int"/>',
        '<FIELD name="ra" datatype="double"/>',
        '<FIELD name="dec" datatype="double"/>',
        '<DATA><TABLEDATA>',
    ]
    for _, r in sys_df.iterrows():
        vot_lines.append(
            f"<TR><TD>{int(r['sys_id'])}</TD><TD>{r['ra_deg']:.7f}</TD><TD>{r['dec_deg']:.7f}</TD></TR>"
        )
    vot_lines.append("</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>")
    vot_bytes = "\n".join(vot_lines).encode("utf-8")

    # Query within 5 arcsec (covers high-PM nearby M dwarfs between J2000 and J2017.5!)
    # Wait: nearby M dwarfs can move up to ~15 arcsec in 17.5 yr! Use 20 arcsec and filter by nearest/magnitude!
    adql = """
    SELECT
      u.sys_id,
      g.source_id, g.ra, g.dec,
      DISTANCE(POINT('ICRS', u.ra, u.dec), POINT('ICRS', g.ra, g.dec)) * 3600.0 AS xmatch_sep_arcsec,
      g.phot_g_mean_mag, g.bp_rp, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
      g.parallax, g.parallax_error, g.pmra, g.pmdec, g.ruwe,
      g.astrometric_excess_noise, g.astrometric_excess_noise_sig,
      g.ipd_gof_harmonic_amplitude, g.ipd_gof_harmonic_phase,
      g.ipd_frac_multi_peak, g.ipd_frac_odd_win,
      g.astrometric_matched_transits, g.visibility_periods_used,
      g.phot_g_n_obs, g.non_single_star,
      f.has_epoch_image, f.has_epoch_astrometry, f.has_residual_image
    FROM tap_upload.cand AS u
    JOIN gaiadr4.gaia_source AS g
      ON 1 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra, u.dec, 0.004))
    JOIN gaiadr4.all_source_flags AS f
      ON g.source_id = f.source_id
    WHERE g.phot_g_mean_mag BETWEEN 12.8 AND 16.2
    """
    sess = requests.Session()
    sess.headers["User-Agent"] = "cal211-research/1.0 (single-threaded polite archival client)"
    resp = sess.post(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        data={
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "UPLOAD": "cand,param:cand_file",
            "QUERY": adql,
        },
        files={"cand_file": ("cand.vot", vot_bytes, "application/x-votable+xml")},
        timeout=120,
    )
    print("Gaia DR4 TAP status:", resp.status_code, "bytes:", len(resp.content), flush=True)
    if resp.status_code != 200:
        print(resp.text[:1000])
        raise RuntimeError(f"Gaia TAP failed: {resp.status_code}")

    g_csv = CAT_DIR / "gdr4_xmatch_raw.csv"
    g_csv.write_bytes(resp.content)
    gdf = pd.read_csv(io.BytesIO(resp.content))
    # Strictly exclude EPIC 211904757 if ever present
    gdf = gdf[~gdf["source_id"].isin(FORBIDDEN_SIDS)].copy()
    print(f"GDR4 matches (G=12.8-16.2, within 14.4\"): {len(gdf)} rows across {gdf['sys_id'].nunique()} systems", flush=True)

    # Also check for nearby Gaia DR4 neighbors within 2.5 arcsec of matched primaries!
    prim_sids = gdf[
        (gdf["phot_g_mean_mag"].between(13.1, 15.95)) & (gdf["has_epoch_image"] == True)
    ].sort_values("xmatch_sep_arcsec").drop_duplicates("sys_id")
    print(f"Unique systems in G=13.1-15.95 with has_epoch_image=True: {len(prim_sids)}", flush=True)

    meta = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "survey_row_counts_in_sep_range": survey_stats,
        "total_raw_measurements": int(len(df)),
        "unique_systems": int(len(sys_df)),
        "gdr4_matches_total": int(len(gdf)),
        "gdr4_matched_systems_in_G_13.1_15.95_with_epoch_image": int(len(prim_sids)),
        "raw_csv_sha256": hashlib.sha256(raw_csv.read_bytes()).hexdigest(),
        "gdr4_csv_sha256": hashlib.sha256(g_csv.read_bytes()).hexdigest(),
    }
    (CAT_DIR / "gather_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
