#!/usr/bin/env python3
"""Step 2: Strictly METADATA-ONLY probe of:
A) Complete target resolution for LP 462-27 (TIC ID, ExoFOP raw JSON/tags/files, SciX/ADS, VizieR catalog hits)
B) Public IR & northern RV archive coverage for LP 462-27 (ZERO new RV values fetched!):
   - CADC TAP (CFHT SPIRou observations, dates, product levels, APERO/LBL/Odometer artifacts)
   - NExScI NEID Archive TAP/API
   - Gemini Archive MAROON-X JSON summary
   - OHP SOPHIE Archive
   - IA2 TNG HARPS-N Archive
   - DACE all instruments check (including HARPN, SOPHIE, etc.)
   - VizieR CfA cone search across ALL catalogs around LP 462-27 (RA=350.40604, Dec=+17.29039)
   - Zenodo search for public SPIRou / NEID / EXPRES / MAROON-X / HPF / SOPHIE / IRD / HARPS-N RV releases
All failures and HTTP responses are explicitly logged."""
import io
import json
import re
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
REPORTS = ROOT / "reports"
LOGS = ROOT / "logs"
REPORTS.mkdir(parents=True, exist_ok=True)
LOGS.mkdir(parents=True, exist_ok=True)

RA = 350.40604
DEC = 17.29039

VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"


def log_probe(log_list, name, status, detail):
    rec = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "endpoint": name,
        "status": status,
        "detail": detail,
    }
    log_list.append(rec)
    print(f"[{name:24s}] {status:10s} | {str(detail)[:140]}", flush=True)


def resolve_tic_and_exofop(logs):
    """Resolve TIC ID via VizieR TICv8.2 (IV/39/tic82) and check ExoFOP raw JSON (NO lightcurves)."""
    tic = -1
    tic_info = {}
    try:
        r = requests.get(
            VIZIER_CFA,
            params={
                "-source": "IV/39/tic82",
                "-c": f"{RA:.5f} {DEC:+.5f}",
                "-c.rs": "30",
                "-out": "TIC,RAJ2000,DEJ2000,Tmag,Vmag,Jmag,Hmag,Kmag,Teff,Rad,Mass,GAIA,HIP,_r",
                "-out.max": "5",
            },
            timeout=20,
        )
        lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
        if len(lines) >= 4:
            hdr = [x.strip() for x in lines[0].split("\t")]
            vals = [x.strip() for x in lines[3].split("\t")]
            tic_info = dict(zip(hdr, vals))
            tic = int(float(tic_info.get("TIC", -1)))
            log_probe(logs, "VizieR_TIC82", "ok", f"TIC {tic} | {tic_info}")
        else:
            log_probe(logs, "VizieR_TIC82", "empty", r.text[:200])
    except Exception as e:
        log_probe(logs, "VizieR_TIC82", "err", str(e))

    exofop = {}
    if tic > 0:
        try:
            url = f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json"
            r = requests.get(url, timeout=20)
            r.raise_for_status()
            d = r.json()
            exofop = {
                "tic": tic,
                "basic_info": d.get("basic_info", {}),
                "tois": d.get("tois", []) or [],
                "ctois": d.get("ctois", []) or [],
                "tags": d.get("tags", []) or [],
                "notes": d.get("notes", []) or [],
                "files": [{"name": f.get("file_name"), "type": f.get("type"), "tag": f.get("tag"), "desc": f.get("description")}
                          for f in (d.get("files", []) or [])],
                "spectroscopy": d.get("spectroscopy", []) or [],
                "imaging": d.get("imaging", []) or [],
            }
            log_probe(logs, "ExoFOP_JSON", "ok",
                      f"TIC {tic}: tois={len(exofop['tois'])} ctois={len(exofop['ctois'])} tags={exofop['tags']} notes={len(exofop['notes'])} files={len(exofop['files'])} spec={len(exofop['spectroscopy'])}")
        except Exception as e:
            log_probe(logs, "ExoFOP_JSON", "err", str(e))
    return tic, tic_info, exofop


def probe_cadc_spirou_lp462_27(logs):
    """Metadata-only query to CADC TAP for CFHT SPIRou observations of LP 462-27."""
    res = {"observations": [], "planes_summary": {}, "public_count": 0}
    # 1. Observations near LP 462-27 (wide 2 arcmin radius to account for high PM ~0.6"/yr!)
    q = (
        "SELECT o.obsID, o.target_name, o.instrument_name, o.proposal_id, o.proposal_pi, "
        "p.productID, p.calibrationLevel, p.dataRelease, p.time_bounds_lower, p.time_bounds_upper, "
        "p.time_exposure, p.energy_bounds_lower, p.energy_bounds_upper, p.dataProductType "
        "FROM caom2.Observation AS o "
        "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        f"WHERE INTERSECTS(CIRCLE('ICRS', {RA:.5f}, {DEC:.5f}, 0.035), p.position_bounds) = 1 "
        "AND o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
        "ORDER BY p.time_bounds_lower ASC"
    )
    try:
        r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
        if r.status_code == 200:
            df = pd.read_csv(io.BytesIO(r.content))
            now_iso = datetime.now(timezone.utc).strftime("%Y-%m-%d")
            pub = df[df["dataRelease"].astype(str) <= now_iso] if "dataRelease" in df.columns else df
            res["total_planes"] = int(len(df))
            res["unique_obsID"] = int(df["obsID"].nunique()) if len(df) else 0
            res["public_planes"] = int(len(pub))
            res["public_obsID"] = int(pub["obsID"].nunique()) if len(pub) else 0
            if len(df):
                res["target_names"] = df["target_name"].value_counts().to_dict()
                res["proposal_ids"] = df["proposal_id"].value_counts().to_dict()
                res["cal_levels"] = df["calibrationLevel"].value_counts().to_dict()
                res["product_types"] = df["dataProductType"].value_counts().to_dict()
                res["productID_sample"] = df["productID"].head(15).tolist()
                res["mjd_min"] = float(df["time_bounds_lower"].min())
                res["mjd_max"] = float(df["time_bounds_upper"].max())
                res["n_nights"] = int(pd.Series(df["time_bounds_lower"]).dropna().apply(lambda x: int(x)).nunique())
                # Save metadata table (NO RVs!)
                df.to_csv(REPORTS / "lp462_27_cadc_spirou_meta.csv", index=False)
            log_probe(logs, "CADC_SPIRou_LP462_27", "ok",
                      f"obsID={res['unique_obsID']} (pub={res['public_obsID']}), planes={res['total_planes']}, nights={res.get('n_nights',0)}, targets={res.get('target_names')}")
        else:
            log_probe(logs, "CADC_SPIRou_LP462_27", f"http_{r.status_code}", r.text[:250])
    except Exception as e:
        log_probe(logs, "CADC_SPIRou_LP462_27", "err", str(e))

    # Also check CADC artifacts for one obsID (if any) to see if APERO/LBL/odometer FITS files exist!
    if res.get("public_obsID", 0) > 0:
        try:
            df = pd.read_csv(REPORTS / "lp462_27_cadc_spirou_meta.csv")
            sample_oid = str(df["obsID"].iloc[0])
            q2 = (
                "SELECT a.uri, a.contentType, a.contentLength, p.productID, p.calibrationLevel "
                "FROM caom2.Observation AS o "
                "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
                "JOIN caom2.Artifact AS a ON p.planeID = a.planeID "
                f"WHERE o.collection = 'CFHT' AND o.obsID = '{sample_oid}'"
            )
            r2 = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q2}, timeout=25)
            if r2.status_code == 200:
                adf = pd.read_csv(io.BytesIO(r2.content))
                res["sample_artifacts"] = adf.to_dict(orient="records")
                log_probe(logs, "CADC_SPIRou_Artifacts", "ok", f"obsID={sample_oid}: {len(adf)} artifacts: {adf['uri'].tolist()[:6]}")
            else:
                log_probe(logs, "CADC_SPIRou_Artifacts", f"http_{r2.status_code}", r2.text[:200])
        except Exception as e:
            log_probe(logs, "CADC_SPIRou_Artifacts", "err", str(e))
    return res


def probe_neid_lp462_27(logs):
    """Metadata-only probe of NExScI NEID archive."""
    res = {}
    # Test NEID TAP endpoint
    for label, url, params in [
        ("NEID_TAP_tables", "https://neid.ipac.caltech.edu/TAP/sync",
         {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": "SELECT TOP 20 table_name FROM tap_schema.tables"}),
        ("NEID_search_api", "https://neid.ipac.caltech.edu/cgi-bin/nstedAPI/nph-nstedAPI",
         {"table": "neid_obs", "format": "csv", "where": f"ra between {RA-0.05:.4f} and {RA+0.05:.4f} and dec between {DEC-0.05:.4f} and {DEC+0.05:.4f}"}),
    ]:
        try:
            r = requests.get(url, params=params, timeout=20)
            res[label] = {"http": r.status_code, "preview": r.text[:300]}
            log_probe(logs, label, f"http_{r.status_code}", r.text[:160].replace("\n", " "))
        except Exception as e:
            res[label] = {"err": str(e)}
            log_probe(logs, label, "err", str(e))
    return res


def probe_maroonx_gemini(logs):
    """Metadata-only probe of Gemini Archive for MAROON-X around LP 462-27."""
    res = {}
    # Gemini Archive JSON summary API (metadata only!)
    url = f"https://archive.gemini.edu/jsonsummary/MAROON-X/ra={RA:.4f}/dec={DEC:.4f}/sr=0.05"
    try:
        r = requests.get(url, timeout=20)
        if r.status_code == 200:
            data = r.json()
            res["lp462_27_count"] = len(data)
            res["sample"] = data[:3]
            log_probe(logs, "Gemini_MAROONX_LP462", "ok", f"{len(data)} records")
        else:
            res["http"] = r.status_code
            log_probe(logs, "Gemini_MAROONX_LP462", f"http_{r.status_code}", r.text[:180])
    except Exception as e:
        res["err"] = str(e)
        log_probe(logs, "Gemini_MAROONX_LP462", "err", str(e))

    # Also check by object name
    for nm in ["GJ4333", "Gl4333", "LP462-27", "HIP115332"]:
        try:
            r = requests.get(f"https://archive.gemini.edu/jsonsummary/MAROON-X/object={nm}", timeout=15)
            if r.status_code == 200:
                d = r.json()
                if len(d) > 0:
                    res[f"obj_{nm}"] = len(d)
                    log_probe(logs, f"Gemini_MX_{nm}", "ok", f"{len(d)} records")
        except Exception:
            pass
    return res


def probe_sophie_and_harpn(logs):
    """Metadata-only probe of OHP SOPHIE archive, IA2 TNG HARPS-N, and DACE instruments."""
    res = {}
    # 1. OHP SOPHIE archive cone search (metadata only!)
    try:
        r = requests.get(
            "http://atlas.obs-hp.fr/sophie/sophie.cgi",
            params={"n": "sophie", "c": "o", "a": "mime=text/csv", "o": "GJ 4333"},
            timeout=20,
        )
        res["sophie_gj4333"] = {"http": r.status_code, "preview": r.text[:300]}
        log_probe(logs, "OHP_SOPHIE_GJ4333", f"http_{r.status_code}", r.text[:150].replace("\n", " "))
    except Exception as e:
        res["sophie_gj4333"] = {"err": str(e)}
        log_probe(logs, "OHP_SOPHIE_GJ4333", "err", str(e))

    # 2. OHP SOPHIE TAP / VizieR check
    try:
        r = requests.get("http://atlas.obs-hp.fr/sophie/", timeout=15)
        log_probe(logs, "OHP_SOPHIE_HOME", f"http_{r.status_code}", f"len={len(r.text)}")
    except Exception as e:
        log_probe(logs, "OHP_SOPHIE_HOME", "err", str(e))

    # 3. IA2 TNG TAP
    for lbl, u in [
        ("IA2_TNG_OBSCORE", f"https://archives.ia2.inaf.it/vo/tap/projects/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+10+table_name+FROM+tap_schema.tables"),
        ("IA2_TNG_V2", "https://archives.ia2.inaf.it/tng/"),
    ]:
        try:
            r = requests.get(u, timeout=15)
            res[lbl] = {"http": r.status_code, "preview": r.text[:250]}
            log_probe(logs, lbl, f"http_{r.status_code}", r.text[:150].replace("\n", " "))
        except Exception as e:
            res[lbl] = {"err": str(e)}
            log_probe(logs, lbl, "err", str(e))

    # 4. DACE check for LP 462-27 across ALL instruments (metadata only: query_database!)
    try:
        import os
        from dace_query.dace import DaceClass
        from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
        prev = os.environ.get("PREV", "")
        dace_rc = Path(prev) / "ref/anonymous" if prev else None
        dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=dace_rc)) if (dace_rc and dace_rc.exists()) else SpectroscopyClass()
        df = dace.query_database(
            limit=500,
            filters={
                "ra_deg": {"min": RA - 0.05, "max": RA + 0.05},
                "dec_deg": {"min": DEC - 0.05, "max": DEC + 0.05},
            },
            output_format="pandas",
        )
        res["dace_lp462_27"] = {
            "n_rows": int(len(df)),
            "instruments": df["instrument_name"].value_counts().to_dict() if len(df) and "instrument_name" in df.columns else {},
            "has_rv": int(df["has_rv"].sum()) if len(df) and "has_rv" in df.columns else 0,
        }
        log_probe(logs, "DACE_LP462_27", "ok", str(res["dace_lp462_27"]))
    except Exception as e:
        res["dace_lp462_27"] = {"err": str(e)}
        log_probe(logs, "DACE_LP462_27", "err", str(e))
    return res


def probe_vizier_rv_catalogs_lp462_27(logs):
    """Metadata-only check of VizieR RV catalogs (SPIRou, SOPHIE, HARPS-N, IRD, HPF, EXPRES, CARMENES, HIRES) around LP 462-27."""
    # Query VizieR metadata (catalog list matching coordinates + keyword 'velocity' or 'radial' or 'SPIRou')
    res = {}
    for kw_label, kw in [
        ("VizieR_LP462_RV", "radial velocity"),
        ("VizieR_LP462_SPIRou", "SPIRou"),
        ("VizieR_LP462_SOPHIE", "SOPHIE"),
        ("VizieR_LP462_HARPSN", "HARPS-N"),
        ("VizieR_LP462_NEID_HPF_IRD", "NEID OR HPF OR IRD OR MAROON-X OR EXPRES"),
    ]:
        try:
            r = requests.get(
                "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                params={
                    "-c": f"{RA:.5f} {DEC:+.5f}",
                    "-c.rs": "30",
                    "-words": kw,
                    "-out.max": "3",
                    "-out": "_r",
                },
                timeout=25,
            )
            cats = re.findall(r"^#RESOURCE=yCat_([^\s]+)|^#Title:\s*(.+)$|^#Table\s+([^\s:]+)", r.text, flags=re.M)
            found = []
            for m in cats:
                txt = "".join(m).strip()
                if txt:
                    found.append(txt)
            # Extract table names specifically
            tbls = sorted(set(re.findall(r"^#Table\s+([^\s:]+)", r.text, flags=re.M)))
            res[kw_label] = tbls[:40]
            log_probe(logs, kw_label, "ok", f"{len(tbls)} tables: {tbls[:10]}")
            time.sleep(0.25)
        except Exception as e:
            res[kw_label] = {"err": str(e)}
            log_probe(logs, kw_label, "err", str(e))
    return res


def probe_zenodo_ir_northern_datasets(logs):
    """Search Zenodo for public SPIRou / NEID / EXPRES / MAROON-X / HPF / IRD / SOPHIE / HARPS-N RV releases."""
    res = {}
    for label, q in [
        ("Zenodo_SPIRou_RV", '"SPIRou" AND ("radial velocity" OR "LBL" OR "APERO" OR "wapiti")'),
        ("Zenodo_NEID_RV", '"NEID" AND "radial velocity"'),
        ("Zenodo_EXPRES_RV", '"EXPRES" AND "radial velocity"'),
        ("Zenodo_MAROONX_RV", '"MAROON-X" AND "radial velocity"'),
        ("Zenodo_HPF_RV", '"HPF" AND "radial velocity" AND "M dwarf"'),
        ("Zenodo_SOPHIE_RV", '"SOPHIE" AND "radial velocity" AND "M dwarf"'),
        ("Zenodo_IRD_RV", '"IRD" AND "Subaru" AND "radial velocity"'),
    ]:
        try:
            r = requests.get("https://zenodo.org/api/records", params={"q": q, "size": 8, "sort": "mostrecent"}, timeout=20)
            if r.status_code == 200:
                hits = []
                for h in r.json().get("hits", {}).get("hits", []):
                    hits.append({
                        "id": h.get("id"),
                        "date": h.get("metadata", {}).get("publication_date", ""),
                        "title": h.get("metadata", {}).get("title", "")[:140],
                        "n_files": len(h.get("files", [])),
                    })
                res[label] = hits
                log_probe(logs, label, "ok", f"{len(hits)} hits; top: {[h['id'] for h in hits[:4]]}")
            else:
                res[label] = f"http_{r.status_code}"
                log_probe(logs, label, f"http_{r.status_code}", r.text[:150])
            time.sleep(0.25)
        except Exception as e:
            res[label] = str(e)
            log_probe(logs, label, "err", str(e))
    return res


def main():
    logs = []
    print("=== STEP 2: METADATA-ONLY IR & NORTHERN RV ARCHIVE PROBE ===", flush=True)
    tic, tic_info, exofop = resolve_tic_and_exofop(logs)
    cadc = probe_cadc_spirou_lp462_27(logs)
    neid = probe_neid_lp462_27(logs)
    mx = probe_maroonx_gemini(logs)
    sophie_hn = probe_sophie_and_harpn(logs)
    viz = probe_vizier_rv_catalogs_lp462_27(logs)
    zen = probe_zenodo_ir_northern_datasets(logs)

    out = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "target": {"name": "LP 462-27", "ra": RA, "dec": DEC, "tic": tic},
        "tic_info": tic_info,
        "exofop": exofop,
        "cadc_spirou": cadc,
        "neid": neid,
        "maroonx_gemini": mx,
        "sophie_harpn_dace": sophie_hn,
        "vizier_lp462_27": viz,
        "zenodo_ir_northern": zen,
        "probe_log": logs,
    }
    (REPORTS / "lp462_27_archive_probe.json").write_text(json.dumps(out, indent=2, default=str))
    (LOGS / "archive_probe_log.json").write_text(json.dumps(logs, indent=2, default=str))
    print("\nSaved reports/lp462_27_archive_probe.json and logs/archive_probe_log.json", flush=True)


if __name__ == "__main__":
    main()
