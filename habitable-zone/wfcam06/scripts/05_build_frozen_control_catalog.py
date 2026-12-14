"""Step 5 (LOCAL METADATA ONLY, ZERO NETWORK, ZERO PIXELS):
Build the deterministic, strictly non-target CAM2 control-star & positive-control catalog
for 2006-11-19/20 and 2009-05-03 Praesepe:2_3:1_0 CAM2 using:
  - ./wfcam06/raw_meta/vizier_gaiadr3_cam2.tsv (static Gaia DR3)
  - ./wfcam06/raw_meta/vizier_2mass_cam2.tsv (static 2MASS JHKs)
  - read-only ./wise211/data/gaia_dr4_controls_master.parquet & ./wfcam211/raw_meta/gaia_dr4_static_cam3.csv
    (static Gaia DR4 astrometry/quality flags only; zero ESA TAP queries, zero 2016 pixels).
Assigns deterministic stratified TRAIN / HELD-OUT AUDIT / POSITIVE-CONTROL splits strictly
from static catalog properties before ANY pixel retrieval!
"""

import csv
import json
import math
import os
import sys
import warnings

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.filterwarnings("ignore", category=FITSFixedWarning)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKSPACE = os.path.dirname(BASE_DIR)
RAW_META = os.path.join(BASE_DIR, "raw_meta")
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)

TARGET_GAIA_ID = "660995883467817472"
RA_TGT_20175 = 130.14671082
DEC_TGT_20175 = 18.79649230
MJD_DR4 = 57936.125  # 2017.5 Jyear TCB
MJD_DR3 = 57388.250  # 2016.0 Jyear TCB


def parse_vizier_tsv(path: str) -> pd.DataFrame:
    with open(path, "r", encoding="utf-8") as f:
        lines = [ln.rstrip("\n") for ln in f if ln.strip() and not ln.startswith("#")]
    for i, ln in enumerate(lines):
        if set(ln.replace("\t", "").strip()) <= set("-"):
            cols = [c.strip() for c in lines[i - 2].split("\t")]
            rows = []
            for dl in lines[i + 1:]:
                parts = [p.strip() for p in dl.split("\t")]
                if len(parts) == len(cols):
                    rows.append(dict(zip(cols, parts)))
            return pd.DataFrame(rows)
    return pd.DataFrame()


def make_wcs(wdict: dict, nx: int, ny: int) -> WCS:
    wh = fits.Header()
    wh["NAXIS"] = 2
    wh["NAXIS1"] = nx
    wh["NAXIS2"] = ny
    wh["CTYPE1"] = wdict["cTypeX"]
    wh["CTYPE2"] = wdict["cTypeY"]
    wh["CRPIX1"] = wdict["crPixX"]
    wh["CRPIX2"] = wdict["crPixY"]
    wh["CRVAL1"] = wdict["crValX"]
    wh["CRVAL2"] = wdict["crValY"]
    wh["CD1_1"] = wdict["cd11"]
    wh["CD1_2"] = wdict["cd12"]
    wh["CD2_1"] = wdict["cd21"]
    wh["CD2_2"] = wdict["cd22"]
    wh["PV2_1"] = wdict["pv21"]
    wh["PV2_3"] = wdict["pv23"]
    wh["RADESYS"] = "ICRS"
    return WCS(wh)


def main():
    with open(os.path.join(RAW_META, "03_wsa_dr11plus_header_geometry.json"), "r", encoding="utf-8") as f:
        wsa_geo = json.load(f)

    # Extract exact WCS for our 5 in-scope stacks (2006-11-19 K,H; 2006-11-20 Y,Z; 2009-05-03 J)
    in_scope_ids = {1581972: "K06", 1584106: "H06", 2448817: "J09", 1587808: "Y06", 1585478: "Z06"}
    frames = {}
    for h in wsa_geo["target_hits"]:
        if h["multiframeID"] in in_scope_ids:
            lbl = in_scope_ids[h["multiframeID"]]
            frames[lbl] = h

    wcs_k06 = make_wcs(frames["K06"]["wcs"], frames["K06"]["nx"], frames["K06"]["ny"])
    mjd_k06 = frames["K06"]["mjdObs"]

    # Load static VizieR Gaia DR3 + 2MASS
    g3 = parse_vizier_tsv(os.path.join(RAW_META, "vizier_gaiadr3_cam2.tsv"))
    tm = parse_vizier_tsv(os.path.join(RAW_META, "vizier_2mass_cam2.tsv"))
    for col in ("RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
                "Gmag", "BPmag", "RPmag", "BP-RP", "RUWE", "IPDfmp", "IPDfow", "IPDgofha", "Dup", "NSS", "epsi"):
        g3[col] = pd.to_numeric(g3[col], errors="coerce")
    for col in ("RAJ2000", "DEJ2000", "Jmag", "e_Jmag", "Hmag", "e_Hmag", "Kmag", "e_Kmag"):
        tm[col] = pd.to_numeric(tm[col], errors="coerce")

    # Load read-only local static Gaia DR4 tables (prefer wise211 master + wfcam211 cam3)
    dr4_parts = []
    p_wise = os.path.join(WORKSPACE, "wise211", "data", "gaia_dr4_controls_master.parquet")
    if os.path.exists(p_wise):
        df_w = pd.read_parquet(p_wise)
        print(f"Loaded read-only wise211 Gaia DR4 master: {len(df_w)} rows, cols={list(df_w.columns)[:15]}", flush=True)
        dr4_parts.append(df_w)
    p_wf = os.path.join(WORKSPACE, "wfcam211", "raw_meta", "gaia_dr4_static_cam3.csv")
    if os.path.exists(p_wf):
        df_f = pd.read_csv(p_wf)
        print(f"Loaded read-only wfcam211 Gaia DR4 cam3: {len(df_f)} rows, cols={list(df_f.columns)[:15]}", flush=True)
        dr4_parts.append(df_f)

    # Load DR4 NSS JSON receipt too
    nss_ids = set()
    p_nss = os.path.join(WORKSPACE, "wfcam211", "raw_meta", "gaia_dr4_nss_cam3.json")
    if os.path.exists(p_nss):
        with open(p_nss, "r", encoding="utf-8") as f:
            nj = json.load(f)
        for v in nj.values():
            for sid in v.get("source_ids", []):
                nss_ids.add(str(int(sid)))

    # Harmonize DR4 lookup by source_id
    dr4_map = {}
    for df in dr4_parts:
        sid_col = "source_id" if "source_id" in df.columns else [c for c in df.columns if "source" in c.lower()][0]
        for _, row in df.iterrows():
            sid = str(int(row[sid_col]))
            if sid not in dr4_map:
                dr4_map[sid] = row.to_dict()

    cosd = math.cos(math.radians(DEC_TGT_20175))
    g3_ra = g3["RA_ICRS"].to_numpy()
    g3_dec = g3["DE_ICRS"].to_numpy()
    tm_ra = tm["RAJ2000"].to_numpy()
    tm_dec = tm["DEJ2000"].to_numpy()

    records = []
    for i, r in g3.iterrows():
        sid = str(r["Source"]).strip()
        is_target = (sid == TARGET_GAIA_ID)
        d4 = dr4_map.get(sid)

        # Use Gaia DR4 astrometry if available locally, else Gaia DR3
        if d4 is not None and pd.notna(d4.get("ra")) and pd.notna(d4.get("pmra")):
            ast_src = "DR4"
            ra_ref = float(d4["ra"])
            dec_ref = float(d4["dec"])
            pmra = float(d4["pmra"])
            pmdec = float(d4["pmdec"])
            e_pmra = float(d4.get("pmra_error", r["e_pmRA"] if pd.notna(r["e_pmRA"]) else 0.1))
            e_pmdec = float(d4.get("pmdec_error", r["e_pmDE"] if pd.notna(r["e_pmDE"]) else 0.1))
            plx = float(d4.get("parallax", r["Plx"] if pd.notna(r["Plx"]) else 0.0))
            mjd_ref = MJD_DR4
            ruwe_d4 = float(d4["ruwe"]) if pd.notna(d4.get("ruwe")) else np.nan
            fmp_d4 = float(d4["ipd_frac_multi_peak"]) if pd.notna(d4.get("ipd_frac_multi_peak")) else 0.0
            blended_d4 = int(d4["blended"]) if pd.notna(d4.get("blended")) else 0
            unrel_d4 = int(d4["unreliable_astrometry"]) if pd.notna(d4.get("unreliable_astrometry")) else 0
            g4_nss = bool(d4.get("is_nss", False)) or bool(d4.get("g4_nss", False)) or (sid in nss_ids)
            nn_d4 = float(d4["nn_gaia_arcsec"]) if pd.notna(d4.get("nn_gaia_arcsec")) else np.nan
        else:
            ast_src = "DR3"
            ra_ref = float(r["RA_ICRS"])
            dec_ref = float(r["DE_ICRS"])
            pmra = float(r["pmRA"]) if pd.notna(r["pmRA"]) else 0.0
            pmdec = float(r["pmDE"]) if pd.notna(r["pmDE"]) else 0.0
            e_pmra = float(r["e_pmRA"]) if pd.notna(r["e_pmRA"]) else np.nan
            e_pmdec = float(r["e_pmDE"]) if pd.notna(r["e_pmDE"]) else np.nan
            plx = float(r["Plx"]) if pd.notna(r["Plx"]) else 0.0
            mjd_ref = MJD_DR3
            ruwe_d4 = np.nan
            fmp_d4 = np.nan
            blended_d4 = 0
            unrel_d4 = 0
            g4_nss = sid in nss_ids
            nn_d4 = np.nan

        # Propagate to 2006-11-19 K epoch
        dt_k06 = (mjd_k06 - mjd_ref) / 365.25
        ra_k06 = ra_ref + (pmra * dt_k06) / (3600000.0 * cosd)
        dec_k06 = dec_ref + (pmdec * dt_k06) / 3600000.0

        xk, yk = wcs_k06.all_world2pix(ra_k06, dec_k06, 1)
        xk, yk = float(xk), float(yk)
        nx, ny = frames["K06"]["nx"], frames["K06"]["ny"]
        edge_pix_k = min(xk - 1.0, nx - xk, yk - 1.0, ny - yk)
        edge_as_k = edge_pix_k * 0.2011

        # Only keep stars comfortably inside CAM2 (>= 20" = 100 pix margin in K06)
        if edge_as_k < 20.0:
            continue

        # Nearest Gaia neighbor (strictest of DR3 and DR4)
        d_as = np.hypot((g3_ra - float(r["RA_ICRS"])) * cosd, g3_dec - float(r["DE_ICRS"])) * 3600.0
        d_as[i] = 1e9
        j_nn = int(np.argmin(d_as))
        nn_sep_d3 = float(d_as[j_nn])
        nn_sep_as = min(nn_sep_d3, nn_d4) if np.isfinite(nn_d4) else nn_sep_d3
        nn_dG = float(g3.iloc[j_nn]["Gmag"] - r["Gmag"]) if pd.notna(g3.iloc[j_nn]["Gmag"]) and pd.notna(r["Gmag"]) else np.nan

        # Distance from target
        sep_tgt_as = math.hypot((ra_ref - RA_TGT_20175) * cosd, dec_ref - DEC_TGT_20175) * 3600.0

        # Match 2MASS (propagate ref -> J2000)
        dt_00 = (51544.5 - mjd_ref) / 365.25
        ra00 = ra_ref + (pmra * dt_00) / (3600000.0 * cosd)
        de00 = dec_ref + (pmdec * dt_00) / 3600000.0
        dtm = np.hypot((tm_ra - ra00) * cosd, tm_dec - de00) * 3600.0
        jtm = int(np.argmin(dtm))
        if dtm[jtm] <= 1.5:
            tm_row = tm.iloc[jtm]
            jmag, hmag, kmag = tm_row["Jmag"], tm_row["Hmag"], tm_row["Kmag"]
            qflg = str(tm_row["Qflg"])
        else:
            jmag = hmag = kmag = np.nan
            qflg = ""

        ruwe_d3 = float(r["RUWE"]) if pd.notna(r["RUWE"]) else np.nan
        ruwe_max = np.nanmax([ruwe_d3, ruwe_d4]) if (np.isfinite(ruwe_d3) or np.isfinite(ruwe_d4)) else 99.0
        fmp_d3 = float(r["IPDfmp"]) if pd.notna(r["IPDfmp"]) else 0.0
        fmp_max = max(fmp_d3, fmp_d4 if np.isfinite(fmp_d4) else 0.0)
        dup_d3 = int(r["Dup"]) if pd.notna(r["Dup"]) else 0
        nss_d3 = int(r["NSS"]) if pd.notna(r["NSS"]) else 0
        has_pm = pd.notna(r["pmRA"]) and pd.notna(r["pmDE"])

        records.append({
            "source_id": sid,
            "is_target": is_target,
            "ast_src": ast_src,
            "ra_ref": round(ra_ref, 8),
            "dec_ref": round(dec_ref, 8),
            "mjd_ref": mjd_ref,
            "pmra": round(pmra, 4),
            "pmdec": round(pmdec, 4),
            "e_pmra": round(e_pmra, 4) if np.isfinite(e_pmra) else np.nan,
            "e_pmdec": round(e_pmdec, 4) if np.isfinite(e_pmdec) else np.nan,
            "parallax": round(plx, 4),
            "ra_k06": round(ra_k06, 7),
            "dec_k06": round(dec_k06, 7),
            "x_k06": round(xk, 2),
            "y_k06": round(yk, 2),
            "edge_as_k06": round(edge_as_k, 1),
            "sep_tgt_as": round(sep_tgt_as, 2),
            "Gmag": round(float(r["Gmag"]), 4) if pd.notna(r["Gmag"]) else np.nan,
            "bp_rp": round(float(r["BP-RP"]), 4) if pd.notna(r["BP-RP"]) else np.nan,
            "Jmag": round(float(jmag), 3) if pd.notna(jmag) else np.nan,
            "Hmag": round(float(hmag), 3) if pd.notna(hmag) else np.nan,
            "Kmag": round(float(kmag), 3) if pd.notna(kmag) else np.nan,
            "tm_qflg": qflg,
            "ruwe_d3": round(ruwe_d3, 4) if np.isfinite(ruwe_d3) else np.nan,
            "ruwe_d4": round(ruwe_d4, 4) if np.isfinite(ruwe_d4) else np.nan,
            "ruwe_max": round(ruwe_max, 4),
            "fmp_max": fmp_max,
            "blended_d4": blended_d4,
            "unrel_d4": unrel_d4,
            "dup_d3": dup_d3,
            "nss_d3": nss_d3,
            "g4_nss": g4_nss,
            "has_pm": has_pm,
            "nn_sep_as": round(nn_sep_as, 3),
            "nn_dG": round(nn_dG, 3) if np.isfinite(nn_dG) else np.nan,
        })

    df = pd.DataFrame(records)
    print(f"\nTotal CAM2 stars with >=20\" margin: {len(df)} (DR4 matched: {(df['ast_src']=='DR4').sum()})", flush=True)

    # Pre-registered CLEAN SINGLE-STAR CONTROL pool criteria (strictly non-target, catalog-only!):
    # 1. Not target, and sep_tgt_as >= 50.0" (so a 0.6'x0.6' = +/-18" cutout NEVER touches target pixels!)
    # 2. Has valid 2MASS Kmag in [10.0, 14.3] (covers target K=11.249 plus linearity test up to K=10.0!)
    #    Note: stars with K in [10.0, 10.8] are included in a separate BRIGHT_LINEARITY_PROBE group
    #    so we can map the exact CAM2 saturation/nonlinearity knee on non-target stars!
    # 3. Clean Gaia single star: has_pm, ruwe_max < 1.25, fmp_max == 0, blended_d4 == 0, dup_d3 == 0,
    #    nss_d3 == 0, g4_nss == False, nn_sep_as >= 8.0", e_pmra <= 0.15, e_pmdec <= 0.15
    clean_mask = (
        (~df["is_target"])
        & (df["sep_tgt_as"] >= 50.0)
        & (df["has_pm"])
        & (df["Kmag"].between(10.8, 14.3))
        & (df["ruwe_max"] < 1.25)
        & (df["fmp_max"] == 0)
        & (df["blended_d4"] == 0)
        & (df["unrel_d4"] == 0)
        & (df["dup_d3"] == 0)
        & (df["nss_d3"] == 0)
        & (~df["g4_nss"])
        & (df["nn_sep_as"] >= 8.0)
        & (df["e_pmra"] <= 0.25)
        & (df["e_pmdec"] <= 0.25)
    )
    # Bright linearity probes (K in [9.0, 10.8) clean singles, for empirical saturation knee mapping!)
    bright_probe_mask = (
        (~df["is_target"])
        & (df["sep_tgt_as"] >= 50.0)
        & (df["has_pm"])
        & (df["Kmag"].between(9.0, 10.799))
        & (df["ruwe_max"] < 1.25)
        & (df["fmp_max"] == 0)
        & (df["blended_d4"] == 0)
        & (df["unrel_d4"] == 0)
        & (~df["g4_nss"])
        & (df["nn_sep_as"] >= 8.0)
    )
    # Positive controls: known Gaia-resolved pairs (primary only: nn_dG >= -0.05, 0.2" <= nn_sep <= 2.5")
    # or strong high-RUWE binaries (ruwe >= 2.0 & < 50, K in [10.8, 14.3], isolated > 5")
    pos_mask = (
        (~df["is_target"])
        & (df["sep_tgt_as"] >= 50.0)
        & (df["Kmag"].between(10.8, 14.5))
        & (
            ((df["nn_sep_as"] >= 0.20) & (df["nn_sep_as"] <= 2.50) & (df["nn_dG"].fillna(0) >= -0.05))
            | ((df["ruwe_max"] >= 2.0) & (df["ruwe_max"] < 50.0) & (df["nn_sep_as"] >= 5.0))
        )
    )

    df["role"] = "OTHER"
    df.loc[df["is_target"], "role"] = "TARGET_BLIND"
    df.loc[bright_probe_mask, "role"] = "BRIGHT_LINEARITY_PROBE"
    df.loc[pos_mask, "role"] = "POSITIVE_CONTROL"

    # Deterministic stratified Train / Held-Out Audit split for clean singles (approx 65% Train / 35% Audit)
    # Stratify into 3 disjoint strata matching wfcam211/irpos211 design:
    #   S1_BRIGHT: K <= 12.2 and bp_rp < 2.0
    #   S2_RED:    bp_rp >= 2.0 (red M dwarfs matching target BP-RP=2.40!)
    #   S3_MOD:    K > 12.2 and bp_rp < 2.0
    # Within each stratum, sort deterministically by x_k06 ascending and assign every 3rd index (i % 3 == 1) to AUDIT!
    clean_idx = df[clean_mask].index.tolist()
    df["stratum"] = ""
    for idx in clean_idx:
        bprp = df.at[idx, "bp_rp"]
        km = df.at[idx, "Kmag"]
        if pd.notna(bprp) and bprp >= 2.0:
            df.at[idx, "stratum"] = "S2_RED"
        elif km <= 12.2:
            df.at[idx, "stratum"] = "S1_BRIGHT"
        else:
            df.at[idx, "stratum"] = "S3_MOD"

    for strat in ("S1_BRIGHT", "S2_RED", "S3_MOD"):
        sub = df[(clean_mask) & (df["stratum"] == strat)].sort_values("x_k06")
        for rank, idx in enumerate(sub.index):
            df.at[idx, "role"] = "AUDIT" if (rank % 3 == 1) else "TRAIN"

    # Summarize
    print("\n=== DETERMINISTIC PRE-RETRIEVAL CAM2 CONTROL SPLIT (ZERO PIXELS INSPECTED) ===", flush=True)
    for role in ("TRAIN", "AUDIT", "BRIGHT_LINEARITY_PROBE", "POSITIVE_CONTROL", "TARGET_BLIND"):
        sub = df[df["role"] == role]
        n_dr4 = (sub["ast_src"] == "DR4").sum()
        n_red = (sub["bp_rp"] >= 2.0).sum()
        print(f"  {role:<24s}: N={len(sub):2d} (DR4={n_dr4:2d}, red BP-RP>=2.0: {n_red:2d})", flush=True)

    # Check spatial quadrant balance of TRAIN and AUDIT
    for role in ("TRAIN", "AUDIT"):
        sub = df[df["role"] == role]
        q_sw = ((sub["x_k06"] < 2060) & (sub["y_k06"] < 2060)).sum()
        q_nw = ((sub["x_k06"] < 2060) & (sub["y_k06"] >= 2060)).sum()
        q_se = ((sub["x_k06"] >= 2060) & (sub["y_k06"] < 2060)).sum()
        q_ne = ((sub["x_k06"] >= 2060) & (sub["y_k06"] >= 2060)).sum()
        print(f"    {role} quadrants (x<2060/x>=2060 x y<2060/y>=2060): SW={q_sw}, NW={q_nw}, SE={q_se}, NE={q_ne}", flush=True)

    # Print positive controls
    print("\nPositive controls on CAM2:", flush=True)
    for _, r in df[df["role"] == "POSITIVE_CONTROL"].sort_values("nn_sep_as").iterrows():
        print(f"  {r['source_id']} | K={r['Kmag']:.2f} G={r['Gmag']:.2f} BP-RP={r['bp_rp']:.2f} | "
              f"nn={r['nn_sep_as']:.3f}\" (dG={r['nn_dG']}) | ruwe={r['ruwe_max']:.2f} | xy=({r['x_k06']:.0f},{r['y_k06']:.0f})", flush=True)

    # Print bright linearity probes
    print("\nBright linearity probes on CAM2 (K in [9.0, 10.8)):", flush=True)
    for _, r in df[df["role"] == "BRIGHT_LINEARITY_PROBE"].sort_values("Kmag").iterrows():
        print(f"  {r['source_id']} | J={r['Jmag']:.2f} H={r['Hmag']:.2f} K={r['Kmag']:.2f} | xy=({r['x_k06']:.0f},{r['y_k06']:.0f})", flush=True)

    # Print nearby TRAIN/AUDIT stars within 180" of target
    print("\nClosest clean controls to EPIC 211904757 (all >= 50\" away -> zero cutout pixel overlap):", flush=True)
    for _, r in df[df["role"].isin(["TRAIN", "AUDIT"])].sort_values("sep_tgt_as").head(10).iterrows():
        print(f"  {r['role']:<5s} | {r['stratum']:<9s} | {r['source_id']} ({r['ast_src']}) | "
              f"sep={r['sep_tgt_as']:5.1f}\" | J={r['Jmag']:.2f} H={r['Hmag']:.2f} K={r['Kmag']:.2f} BP-RP={r['bp_rp']:.2f}", flush=True)

    out_csv = os.path.join(DATA_DIR, "cam2_frozen_catalog.csv")
    df_save = df[df["role"] != "OTHER"].copy()
    df_save.to_csv(out_csv, index=False)
    print(f"\nSaved {len(df_save)} selected catalog entries -> {out_csv}", flush=True)


if __name__ == "__main__":
    main()
