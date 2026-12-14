"""Step 4 (HEADER-ONLY / METADATA-ONLY, ZERO PIXELS):
1. Verify exact 1-to-1 ESO 60.A-9250(A) <-> WSA UKIDSSDR11PLUS frame provenance for
   2006-11-19, 2006-11-20, and 2009-05-03 (Praesepe:2_3:1_0 CAM2).
2. Inspect WSA GetImage / MultiGetImage HTML forms (metadata only, ZERO pixels) to confirm
   public FITS cutout retrieval mechanism.
3. Query VizieR CfA (I/355/gaiadr3 + II/246/out) across the CAM2 detector footprint
   to inventory strictly non-target field control stars and Gaia-resolved positive-control binaries.
   Also check overlap with read-only local static Gaia DR4 tables (./wise211, ./wfcam211).
"""

import csv
import io
import json
import math
import os
import re
import sys
from datetime import datetime, timezone

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_guard import guarded_request, save_json, get_cumulative_network_bytes, check_disk_free

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKSPACE = os.path.dirname(BASE_DIR)
RAW_META = os.path.join(BASE_DIR, "raw_meta")

TARGET_GAIA_ID = "660995883467817472"
RA_TGT = 130.14671082
DEC_TGT = 18.79649230


def main():
    print("=== STEP 4: ESO<->WSA PROVENANCE, WSA CUTOUT FORM & CAM2 STATIC CONTROL CATALOG ===", flush=True)
    check_disk_free()

    with open(os.path.join(RAW_META, "03_wsa_dr11plus_header_geometry.json"), "r", encoding="utf-8") as f:
        wsa_geo = json.load(f)
    with open(os.path.join(RAW_META, "02_wcs_footprint_and_wsa_meta.json"), "r", encoding="utf-8") as f:
        eso_meta = json.load(f)

    # 1. Cross-verify ESO 60.A-9250(A) raw frames vs WSA UKIDSSDR11PLUS hits
    eso_1_0 = eso_meta["praesepe_2_3_1_0_frames"]
    wsa_hits = wsa_geo["target_hits"]

    eso_by_date_filt = {}
    for e in eso_1_0:
        k = (e["date_obs"][:10], e["filter"])
        eso_by_date_filt.setdefault(k, []).append(e)

    wsa_stacks = [h for h in wsa_hits if h["frameType"] in ("stack", "leavstack", "leav", "deepleavstack")]
    print("\n--- ESO 60.A-9250(A) vs WSA UKIDSSDR11PLUS (Praesepe:2_3:1_0) ---", flush=True)
    provenance_links = []
    for h in sorted(wsa_stacks, key=lambda z: (z["utDate"], z["filt"], z["frameType"])):
        ut = h["utDate"][:10]
        eso_matches = eso_by_date_filt.get((ut, h["filt"]), [])
        eso_obsnums = sorted(set(e["obsnum"] for e in eso_matches))
        eso_origs = [e["origfile"] for e in eso_matches]
        in_scope = ut in ("2006-11-19", "2006-11-20", "2009-05-03") and h["frameType"] != "deepleavstack"
        rec = {
            "multiframeID": h["multiframeID"],
            "extNum": h["extNum"],
            "camNum": h["camNum"],
            "utDate": ut,
            "filt": h["filt"],
            "frameType": h["frameType"],
            "project": h["project"],
            "obsNum_wsa": h["obsNum"],
            "mjdObs": h["mjdObs"],
            "expTime": h["expTime"],
            "totalExpTime": h["totalExpTime"],
            "nuStep": h["nuStep"],
            "njitter": h["njitter"],
            "seeing_arcsec": h["seeing_arcsec"],
            "avStellarEll": h["avStellarEll"],
            "photZPCat": h["photZPCat"],
            "abSatMag": h["abSatMag"],
            "avSaturLevel": h["avSaturLevel"],
            "pixscale_as": h["pixscale_as"],
            "fileName": h["fileName"],
            "eso_raw_count": len(eso_matches),
            "eso_obsnums": eso_obsnums,
            "eso_origfiles": eso_origs[:4],
            "in_scope_2006_2009": in_scope,
        }
        provenance_links.append(rec)
        print(
            f"  {'IN-SCOPE ' if in_scope else 'EXCLUDED '} | {ut} | {h['filt']:<2s} | {h['frameType']:<13s} | "
            f"mfID={h['multiframeID']} | obsNum={h['obsNum']} (ESO={eso_obsnums}, n={len(eso_matches)}) | "
            f"FWHM={h['seeing_arcsec']:.3f}\" pix={h['pixscale_as']:.4f}\" abSat={h['abSatMag']:.2f} | "
            f"{os.path.basename(h['fileName'])}",
            flush=True,
        )

    # 2. Inspect WSA GetImage & MultiGetImage HTML forms (metadata-only, ZERO pixels)
    wsa_forms = {}
    for label, url in [
        ("getImage_form", "http://wsa.roe.ac.uk:8080/wsa/getImage_form.jsp"),
        ("MultiGetImage_form", "http://wsa.roe.ac.uk:8080/wsa/MultiGetImage_form.jsp"),
    ]:
        r = guarded_request("GET", url, mode="HEADER_ONLY_METADATA", note=f"Inspect WSA {label}", timeout=30)
        with open(os.path.join(RAW_META, f"wsa_{label}.html"), "w", encoding="utf-8") as f:
            f.write(r.text)
        action = re.search(r'<form[^>]*action=["\']([^"\']+)["\']', r.text, flags=re.I)
        inputs = re.findall(r'<input[^>]*name=["\']([^"\']+)["\'][^>]*', r.text, flags=re.I)
        selects = re.findall(r'<select[^>]*name=["\']([^"\']+)["\'][^>]*', r.text, flags=re.I)
        wsa_forms[label] = {
            "status": r.status_code,
            "action": action.group(1) if action else None,
            "inputs": sorted(set(inputs)),
            "selects": sorted(set(selects)),
        }
        print(f"\nWSA {label}: action={wsa_forms[label]['action']}, inputs={wsa_forms[label]['inputs']}, selects={wsa_forms[label]['selects']}", flush=True)

    # 3. Determine exact CAM2 sky footprint from 2006-11-19 K leavstack (mfID=1581972)
    k06 = [h for h in wsa_hits if h["multiframeID"] == 1581972][0]
    wbox = k06["wcs"]
    ra_min, ra_max = wbox["minRa"], wbox["maxRa"]
    dec_min, dec_max = wbox["minDec"], wbox["maxDec"]
    ra_cen = 0.5 * (ra_min + ra_max)
    dec_cen = 0.5 * (dec_min + dec_max)
    print(f"\n2006-11-19 K CAM2 footprint: RA=[{ra_min:.5f}, {ra_max:.5f}], Dec=[{dec_min:.5f}, {dec_max:.5f}], center=({ra_cen:.5f}, {dec_cen:.5f})", flush=True)

    # 4. Check read-only local static Gaia DR4 tables in ./wfcam211 and ./wise211
    local_gaia_coverage = {}
    for rel in (
        "wfcam211/raw_meta/gaia_dr4_static_cam3.csv",
        "wise211/data/gaia_dr4_controls_20arcmin.csv",
    ):
        p = os.path.join(WORKSPACE, rel)
        if os.path.exists(p):
            with open(p, "r", encoding="utf-8") as f:
                dr = list(csv.DictReader(f))
            ras = [float(x.get("ra", x.get("RA_ICRS", "nan"))) for x in dr if x.get("ra") or x.get("RA_ICRS")]
            decs = [float(x.get("dec", x.get("DE_ICRS", "nan"))) for x in dr if x.get("dec") or x.get("DE_ICRS")]
            in_cam2 = sum(1 for a, d in zip(ras, decs) if ra_min <= a <= ra_max and dec_min <= d <= dec_max)
            local_gaia_coverage[rel] = {
                "rows": len(dr),
                "ra_range": [round(min(ras), 5), round(max(ras), 5)] if ras else None,
                "dec_range": [round(min(decs), 5), round(max(decs), 5)] if decs else None,
                "n_inside_2006_cam2": in_cam2,
                "columns": list(dr[0].keys()) if dr else [],
            }
            print(f"Local read-only {rel}: {len(dr)} rows, {in_cam2} inside 2006 CAM2!", flush=True)

    # Also list any csv files in wise211/data just to see static Gaia tables
    wise_data = os.path.join(WORKSPACE, "wise211", "data")
    if os.path.isdir(wise_data):
        for fn in sorted(os.listdir(wise_data)):
            if fn.endswith(".csv"):
                p = os.path.join(wise_data, fn)
                with open(p, "r", encoding="utf-8") as f:
                    r_csv = csv.DictReader(f)
                    cols = r_csv.fieldnames or []
                    if "ra" in cols and "dec" in cols:
                        dr = list(r_csv)
                        in_cam2 = sum(1 for x in dr if ra_min <= float(x["ra"]) <= ra_max and dec_min <= float(x["dec"]) <= dec_max)
                        print(f"Local read-only wise211/data/{fn}: {len(dr)} rows, {in_cam2} inside 2006 CAM2", flush=True)

    # 5. Query VizieR CfA (I/355/gaiadr3 and II/246/out 2MASS) across the entire 2006 CAM2 footprint!
    # Radius 10.5 arcmin from CAM2 center covers the entire 13.6' x 13.6' chip (half-diag = 9.65')!
    viz_url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    r_g3 = guarded_request(
        "GET",
        viz_url,
        mode="HEADER_ONLY_METADATA",
        note="VizieR I/355/gaiadr3 static catalog across 2006 CAM2 footprint (r=10.5 arcmin)",
        params={
            "-source": "I/355/gaiadr3",
            "-c": f"{ra_cen:.6f} {dec_cen:+.6f}",
            "-c.rm": "10.5",
            "-out": "Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,e_pmRA,pmDE,e_pmDE,Gmag,BPmag,RPmag,BP-RP,RUWE,IPDfmp,IPDfow,IPDgofha,Dup,NSS,epsi,sepsi",
            "-out.max": "5000",
        },
        timeout=60,
    )
    r_g3.raise_for_status()
    g3_path = os.path.join(RAW_META, "vizier_gaiadr3_cam2.tsv")
    with open(g3_path, "w", encoding="utf-8") as f:
        f.write(r_g3.text)

    r_2m = guarded_request(
        "GET",
        viz_url,
        mode="HEADER_ONLY_METADATA",
        note="VizieR II/246/out 2MASS static catalog across 2006 CAM2 footprint (r=10.5 arcmin)",
        params={
            "-source": "II/246/out",
            "-c": f"{ra_cen:.6f} {dec_cen:+.6f}",
            "-c.rm": "10.5",
            "-out": "2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg",
            "-out.max": "5000",
        },
        timeout=60,
    )
    r_2m.raise_for_status()
    twom_path = os.path.join(RAW_META, "vizier_2mass_cam2.tsv")
    with open(twom_path, "w", encoding="utf-8") as f:
        f.write(r_2m.text)

    def parse_vizier_tsv(text: str) -> list[dict]:
        lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
        # Find header line, unit line, dashed separator line
        for i, ln in enumerate(lines):
            if set(ln.replace("\t", "").strip()) <= set("-"):
                cols = [c.strip() for c in lines[i - 2].split("\t")]
                out_rows = []
                for dl in lines[i + 1:]:
                    parts = [p.strip() for p in dl.split("\t")]
                    if len(parts) == len(cols):
                        out_rows.append(dict(zip(cols, parts)))
                return out_rows
        return []

    g3_rows = parse_vizier_tsv(r_g3.text)
    twom_rows = parse_vizier_tsv(r_2m.text)
    print(f"\nVizieR CAM2 static catalogs: Gaia DR3={len(g3_rows)} stars, 2MASS={len(twom_rows)} stars", flush=True)

    # Cross-match 2MASS to Gaia DR3 (propagated to J2000) strictly inside CAM2 with >=15" edge margin
    # Count non-target bright unsaturated K in [10.0, 14.5] clean single stars!
    cosd = math.cos(math.radians(dec_cen))
    g_ra = np.array([float(x["RA_ICRS"]) for x in g3_rows])
    g_dec = np.array([float(x["DE_ICRS"]) for x in g3_rows])

    tm_ra = np.array([float(x["RAJ2000"]) for x in twom_rows])
    tm_dec = np.array([float(x["DEJ2000"]) for x in twom_rows])

    n_clean_k = 0
    n_clean_red = 0
    n_pos_bin = 0
    for idx, g in enumerate(g3_rows):
        sid = g["Source"]
        if sid == TARGET_GAIA_ID:
            continue
        ra = g_ra[idx]
        dec = g_dec[idx]
        # Inside CAM2 with 15" (0.0042 deg) margin
        if not (ra_min + 0.005 <= ra <= ra_max - 0.005 and dec_min + 0.005 <= dec <= dec_max - 0.005):
            continue
        # Nearest Gaia neighbor
        d_as = np.hypot((g_ra - ra) * cosd, g_dec - dec) * 3600.0
        d_as[idx] = 1e9
        nn_sep = float(np.min(d_as))

        # Match 2MASS (propagate 2016->2000)
        pmra = float(g["pmRA"]) if g["pmRA"] else 0.0
        pmde = float(g["pmDE"]) if g["pmDE"] else 0.0
        ra00 = ra - (pmra * 16.0) / (3600000.0 * cosd)
        de00 = dec - (pmde * 16.0) / 3600000.0
        dt_as = np.hypot((tm_ra - ra00) * cosd, tm_dec - de00) * 3600.0
        jmin = int(np.argmin(dt_as))
        if dt_as[jmin] > 1.5:
            continue
        tm = twom_rows[jmin]
        if not tm["Kmag"]:
            continue
        kmag = float(tm["Kmag"])
        ruwe = float(g["RUWE"]) if g["RUWE"] else 99.0
        fmp = int(g["IPDfmp"]) if g["IPDfmp"] else 99
        dup = int(g["Dup"]) if g["Dup"] else 0
        nss = int(g["NSS"]) if g["NSS"] else 0
        bprp = float(g["BP-RP"]) if g["BP-RP"] else np.nan

        if 10.5 <= kmag <= 14.5:
            if nn_sep >= 8.0 and ruwe < 1.25 and fmp == 0 and dup == 0 and nss == 0:
                n_clean_k += 1
                if np.isfinite(bprp) and bprp >= 2.0:
                    n_clean_red += 1
            elif (0.2 <= nn_sep <= 2.5) or ruwe >= 2.0 or fmp >= 5:
                n_pos_bin += 1

    print(f"Strictly non-target CAM2 static pool (K in [10.5, 14.5]): clean isolated singles={n_clean_k} (red BP-RP>=2.0: {n_clean_red}), binary/RUWE pos controls={n_pos_bin}", flush=True)

    out = {
        "mode": "HEADER_ONLY_METADATA",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "provenance_links": provenance_links,
        "wsa_forms": wsa_forms,
        "cam2_footprint_2006_k": wbox,
        "local_gaia_coverage": local_gaia_coverage,
        "cam2_static_catalog_counts": {
            "gaia_dr3_total": len(g3_rows),
            "twomass_total": len(twom_rows),
            "nontarget_clean_singles_K_10p5_14p5": n_clean_k,
            "nontarget_clean_red_bprp_ge_2": n_clean_red,
            "nontarget_binary_or_ruwe_positives": n_pos_bin,
        },
        "cumulative_network_bytes": get_cumulative_network_bytes(),
    }
    out_path = os.path.join(RAW_META, "04_provenance_and_control_inventory.json")
    sha = save_json(out_path, out)
    print(f"\nSaved {out_path} (sha256={sha}, cum_net={out['cumulative_network_bytes']} B)", flush=True)


if __name__ == "__main__":
    main()
