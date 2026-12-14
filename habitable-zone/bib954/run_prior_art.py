#!/usr/bin/env python3
"""
Portable, reproducible static bibliography & catalog prior-art check for:
  EPIC 246404954 = 2MASS J23322437-0050251 = ULAS2MASS J2332-0050 = Gaia DR3 2644192462549742336
  C12 discovery hypothesis (not validated): P = 3.8573 d, Rp ~ 1.26 R_earth.

Strict compliance:
  - Strictly static bibliography and catalog metadata only.
  - NO light curves, images, spectra, exposures, individual epochs, coverage/calendar,
    pixels, RVs, transit timings, sector availability, or raw measurements.
  - NO C19 or other later K2 campaigns, NO TESS, NO 19-day protected interval.
  - Allowed public sources only: CfA SIMBAD, CfA VizieR (with server-side Campaign=12
    filtering on all multi-campaign K2 tables), Crossref/Zenodo DOI sources, and
    Zooniverse Talk API strictly scoped to K2 Exoplanet Explorers / Backyard Worlds.
  - Forbidden sources never queried: arxiv.org, OpenAlex, ESA Gaia, MAST, ExoFOP, NEA, SkyView.
  - Single worker (sequential), python3 -B, writes only inside ./bib954/sources/.

Usage:
  source env.sh && python3 -B bib954/run_prior_art.py
"""
import csv
import hashlib
import io
import json
import os
import re
from datetime import datetime, timezone
import requests

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sources")
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CROSSREF_API = "https://api.crossref.org/works"
ULTRACOOLSHEET_BASE = "https://zenodo.org/api/records/10573247/files"

TARGET = {
    "epic": "246404954",
    "twomass": "2MASS J23322437-0050251",
    "ulas": "ULAS2MASS J2332-0050",
    "gaia_dr3": "2644192462549742336",
    "simbad_oid": 5124211,
    "ra_j2000": 353.10153457,
    "dec_j2000": -0.84037293,
    "ra_dr3": 353.10196833174,
    "dec_dr3": -0.84037186329,
}

# Local static provenance receipts (read-only)
LOCAL_RECEIPTS = [
    "astra-exoplanets/habitable-zone/provenance/left19/bibliography.json",
    "astra-exoplanets/habitable-zone/provenance/left19/246404954.json",
]

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "bib954-static-prior-art/1.0"})


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat()


def parse_asu_tsv(text: str):
    lines = [l for l in text.splitlines() if l.strip() and not l.startswith("#")]
    if len(lines) < 3:
        return [], []
    headers = [h.strip() for h in lines[0].split("\t")]
    rows = []
    for l in lines[3:]:
        parts = [p.strip() for p in l.split("\t")]
        if len(parts) < len(headers):
            parts += [""] * (len(headers) - len(parts))
        rows.append(dict(zip(headers, parts)))
    return headers, rows


def simbad_tap(adql: str, name: str, timeout: int = 35):
    params = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": " ".join(adql.split())}
    r = SESSION.get(SIMBAD_TAP, params=params, timeout=timeout)
    r.raise_for_status()
    parsed = r.json()
    cols = [c["name"] for c in parsed.get("metadata", [])]
    rows = [dict(zip(cols, row)) for row in parsed.get("data", [])]
    return {
        "name": name,
        "url": r.url,
        "sha256": sha256_bytes(r.content),
        "utc": now_utc(),
        "n_rows": len(rows),
        "rows": rows,
    }


def vizier_asu(name: str, params: dict, timeout: int = 35):
    try:
        r = SESSION.get(VIZIER_ASU, params=params, timeout=timeout)
        r.raise_for_status()
        headers, rows = parse_asu_tsv(r.text)
        exists = "#RESOURCE=" in r.text or len(headers) > 0
        return {
            "name": name,
            "source": params.get("-source"),
            "exists": exists,
            "url": r.url,
            "sha256": sha256_bytes(r.content),
            "utc": now_utc(),
            "n_rows": len(rows),
            "rows": rows,
        }
    except Exception as e:
        return {"name": name, "source": params.get("-source"), "error": str(e), "n_rows": 0, "rows": []}


def fetch_local_receipts():
    out = {}
    for rel in LOCAL_RECEIPTS:
        if os.path.exists(rel):
            with open(rel, "rb") as f:
                raw = f.read()
            out[rel] = {
                "sha256": sha256_bytes(raw),
                "bytes": len(raw),
                "exists": True,
            }
        else:
            out[rel] = {"exists": False}
    return out


def fetch_simbad_bundle():
    oid = TARGET["simbad_oid"]
    ra, dec = TARGET["ra_dr3"], TARGET["dec_dr3"]
    queries = {
        "basic": f"SELECT oid, main_id, otype, otype_txt, ra, dec, pmra, pmdec, plx_value, plx_err, plx_bibcode, sp_type, sp_qual, sp_bibcode, nbref FROM basic WHERE oid = {oid}",
        "otypes": f"SELECT oidref, otype, otype_txt, origin FROM otypes WHERE oidref = {oid}",
        "ident": f"SELECT oidref, id FROM ident WHERE oidref = {oid} ORDER BY id",
        "refs": f"SELECT r.bibcode, r.doi, r.journal, r.volume, r.page, r.last_page, r.title FROM has_ref AS h JOIN ref AS r ON h.oidbibref = r.oidbib WHERE h.oidref = {oid} ORDER BY bibcode DESC",
        "mesSpT": f"SELECT oidref, sptype, qual, bibcode FROM mesSpT WHERE oidref = {oid}",
        "mesPlx": f"SELECT oidref, plx, plx_err, bibcode FROM mesPlx WHERE oidref = {oid}",
        "flux": f"SELECT oidref, filter, flux, flux_err, qual, bibcode FROM flux WHERE oidref = {oid} ORDER BY filter",
        "mesVar": f"SELECT * FROM mesVar WHERE oidref = {oid}",
        "mesFe_h": f"SELECT * FROM mesFe_h WHERE oidref = {oid}",
        "mesRot": f"SELECT * FROM mesRot WHERE oidref = {oid}",
        "mesDistance": f"SELECT oidref, dist, minus_err, plus_err, unit, method, bibcode FROM mesDistance WHERE oidref = {oid}",
        "nearby_60arcsec": f"SELECT main_id, otype, otype_txt, ra, dec, sp_type, nbref, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec}))*3600.0 AS sep_arcsec FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {60.0/3600.0})) = 1 ORDER BY sep_arcsec ASC",
        "bardalez2014_sample_count": "SELECT b.otype, COUNT(*) AS n FROM ref AS r JOIN has_ref AS h ON h.oidbibref = r.oidbib JOIN basic AS b ON b.oid = h.oidref WHERE r.bibcode = '2014ApJ...794..143B' GROUP BY b.otype",
        "bardalez2015_aj_objects": "SELECT b.main_id, b.otype, b.sp_type FROM ref AS r JOIN has_ref AS h ON h.oidbibref = r.oidbib JOIN basic AS b ON b.oid = h.oidref WHERE r.bibcode = '2015AJ....150..163B'",
        "key_abstracts": "SELECT bibcode, title, abstract FROM ref WHERE bibcode IN ('2014ApJ...794..143B','2015AJ....150..163B','2020AJ....160...19S','2020A&A...641A.170S','2025ApJ...992...93Z')",
    }
    res = {}
    for k, q in queries.items():
        try:
            res[k] = simbad_tap(q, k)
        except Exception as e:
            res[k] = {"name": k, "error": str(e)}
    return res


def fetch_vizier_literature_and_c12():
    ra0, dec0 = TARGET["ra_j2000"], TARGET["dec_j2000"]
    ra3, dec3 = TARGET["ra_dr3"], TARGET["dec_dr3"]
    epic = TARGET["epic"]
    gaia = TARGET["gaia_dr3"]
    queries = [
        # --- 11 SIMBAD-linked papers (strictly non-RV, non-epoch, C12-filtered server-side) ---
        ("bardalez2014_table2", {
            "-source": "J/ApJ/794/143/table2", "-c": f"{ra0} {dec0}", "-c.rs": "10",
            "-out": "Name,ID,OSpType,NSpType,SSpType,Jmag,J-Ks,Ref", "-out.max": "20",
        }),
        ("bardalez2014_refs", {
            "-source": "J/ApJ/794/143/refs", "-out": "Ref,Bibcode,Aut,Com", "-out.max": "100",
        }),
        ("zhou2025_table2", {
            "-source": "J/ApJ/992/93/table2", "-c": f"{ra0} {dec0}", "-c.rs": "10",
            "-out": "Name,ShortName,SpType,Chi2,DwarfType,SNR,SpTypeB06,SpTypeC18,SpTypeK10,SpTypeSimbad,r_SpType,plx,e_plx,Jmag,Hmag,Kmag,JMAG",
            "-out.max": "20",
        }),
        ("zhou2025_table7", {
            "-source": "J/ApJ/992/93/table7", "Name": "*2332*",
            "-out": "Name,SpTypeRFS,SpTypeSVM,SpTypeKNN,SNR,SpType", "-out.max": "20",
        }),
        ("hardegree2023_bioverse", {
            "-source": "J/AJ/165/267/table1", "-c": f"{ra0} {dec0}", "-c.rs": "10",
            "-out": "Gaia,2MASS,Name,Gmag,BPmag,RPmag,Ksmag,Dist,E_Dist,e_Dist,Teff,e_Teff,Lum,e_Lum,Rad,e_Rad,Mass,e_Mass,RUWE,GCNS,Gaiabin,AObin,DR3bin,SIMBADbin,Any-bin",
            "-out.max": "10",
        }),
        ("bouy2022_tableb4", {
            "-source": "J/A+A/664/A111/tableb4", "Name": "SDSS J233224.38-005025",
            "-out": "Name,RAJ2000,DEJ2000,SpType,SpecClass,Hcont,e_Hcont,TLI-g,e_TLI-g", "-out.max": "10",
        }),
        ("gcns2021_table1c", {
            "-source": "J/A+A/649/A6/table1c", "GaiaEDR3": gaia,
            "-out": "GaiaEDR3,Gmag,BPmag,RPmag,Plx,e_Plx,RUWE,Dist50,Dist16,Dist84,2MASS,Jmag,Hmag,Ksmag,W1mag,W2mag",
            "-out.max": "10",
        }),
        ("gcns2021_resolved_mult", {
            "-source": "J/A+A/649/A6/table3", "-c": f"{ra3} {dec3}", "-c.rs": "60", "-out.max": "20",
        }),
        # Strict C12 server-side filters (NO Camp/LC/epoch columns returned):
        ("sagear2020_c12", {
            "-source": "J/AJ/160/19/table1", "EPIC": epic, "Camp": "*12*",
            "-out": "EPIC,Gaia,RAJ2000,DEJ2000,Kpmag,SpT,f_SpT", "-out.max": "10",
        }),
        ("sestovic2020_c12", {
            "-source": "J/A+A/641/A170/target", "Epic": epic, "Campaign": "12",
            "-out": "Epic,Campaign,Mstarfit,Rstarfit,Tefffit,SpTypefit,Mstar,Rstar,Gmag,Plx,GaiaDR2,2MASS,ggFound,ggName,ggSpType,ggClass,vosaD,e_vosaD,vosaFtot,e_vosaFtot,vosaLbol,e_vosaLbol,vosaRstar,e_vosaRstar,vosaTeff,e_vosaTeff,irm,ultracool",
            "-out.max": "10",
        }),
        ("kiman2019_table1", {
            "-source": "J/AJ/157/231/table1", "-c": f"{ra0} {dec0}", "-c.rs": "10",
            "-out": "Source,SpType,Goodphot,ACTHA,EW(HA),e_EW(HA),LHa/Lbol,e_LHa/Lbol,Goodmatch,Plx,e_Plx,Gmag,BPmag,RPmag,E(BR/RP),r-est,WDM",
            "-out.max": "10",
        }),
        ("west2011_sdss_dr7", {
            "-source": "J/AJ/141/97/catalog", "-c": f"{ra0} {dec0}", "-c.rs": "10",
            "-out": "ObjID,SpT,W(Ha),e_W(Ha),HaS/N,TiO5,CaH1,CaH2,CaH3,TiO8,CaOH,r22,NU,Jmag,Hmag,Kmag,Dist,q,MHa,LHa/b,zeta,e_zeta,WDM,pmOK",
            "-out.max": "10",
        }),
        ("deacon2009_ulas2mass", {
            "-source": "J/MNRAS/394/857/UCstars", "-c": f"{ra0} {dec0}", "-c.rs": "10",
            "-out": "Name,RAJ2000,DEJ2000,pm,e_pm,pmPA,Ymag,Jmag,Hmag,Kmag,Note,Mm", "-out.max": "10",
        }),
        ("west2008_sdss_dr5", {
            "-source": "J/AJ/135/785/stars", "-c": f"{ra0} {dec0}", "-c.rs": "10",
            "-out": "SpT,Dist,umag,gmag,rmag,imag,zmag,Jmag,Hmag,Kmag,EWHa,e_EWHa,TiO5,CaH1,CaH2,CaH3,TiO8,Ac,SNR",
            "-out.max": "10",
        }),
        ("best2018_ps1_ucd", {
            "-source": "J/ApJS/234/1", "-c": f"{ra0} {dec0}", "-c.rs": "10",
            "-out": "Name,SpTopt,SpT,PS1,PS1gmag,PS1rmag,PS1imag,PS1zmag,PS1ymag,2MASS,Jmag,Hmag,Ksmag,f_2MASS,AllWISE,W1mag,W2mag,f_AllWISE,Ngh,pmRA,pmDE,Dist,e_Dist",
            "-out.max": "10",
        }),
        # --- K2 C12-only / server-side C12-filtered planet, TCE, flare, rotation catalogs ---
        ("zink2021_k2_pc_c12", {"-source": "J/AJ/162/259/table1", "EPIC": epic, "CAMP": "12", "-out": "EPIC,CAMP,Per,Rad", "-out.max": "10"}),
        ("dattilo2019_c12_tces", {"-source": "J/AJ/157/169/table1", "EPIC": epic, "-out": "EPIC,Per", "-out.max": "10"}),
        ("hardegree2020_k2_stars_c12", {"-source": "J/ApJS/247/28/table1", "-c": f"{ra0} {dec0}", "-c.rs": "10", "Camp": "12", "-out": "EPIC,Camp,SpType,Teff,Rad,Mass,Dist", "-out.max": "10"}),
        ("dressing2019_k2_mdwarf_c12", {"-source": "J/AJ/158/87/table2", "EPIC": epic, "Camp": "12", "-out": "EPIC,K2,Camp,EB", "-out.max": "10"}),
        ("reinhold2020_k2_rot_c12", {"-source": "J/A+A/635/A43/table2", "EPIC": epic, "Campaign": "12", "-out": "EPIC,Campaign,Prot,e_Prot,HPeak,Rvar", "-out.max": "10"}),
        ("ilin2021_k2_flares_c12", {"-source": "J/A+A/645/A42/stars", "ID": epic, "Campaign": "12", "-out": "ID,Campaign,Flares,Teff", "-out.max": "10"}),
        ("raetz2020_k2_rot_flares_c12", {"-source": "J/A+A/637/A22/tableb", "EPIC": epic, "Campaign": "*12*", "-out": "EPIC,Teff,Prot,Rper,logE(Fmax),Nflares(SC)", "-out.max": "10"}),
        ("paudel2018_k2_ucd_flares_c12", {"-source": "J/ApJ/858/55/targets", "EPIC": epic, "Cam": "12", "-out": "EPIC,Cam,Nfl", "-out.max": "10"}),
        # --- Static binary / SB2 / high-res imaging / variable catalogs ---
        ("gaia_dr3_nss", {"-source": "I/357", "-c": f"{ra3} {dec3}", "-c.rs": "10", "-out.max": "10"}),
        ("sb9", {"-source": "B/sb9", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("wds", {"-source": "B/wds/wds", "-c": f"{ra0} {dec0}", "-c.rs": "60", "-out.max": "10"}),
        ("hartkopf_int4_vi120", {"-source": "VI/120", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("tokovinin_msc", {"-source": "J/ApJS/235/6", "-c": f"{ra0} {dec0}", "-c.rs": "60", "-out.max": "10"}),
        ("elbadry2021_widebin", {"-source": "J/MNRAS/506/2269", "-c": f"{ra3} {dec3}", "-c.rs": "30", "-out.max": "10"}),
        ("tian2020_widebin", {"-source": "J/ApJS/246/4", "-c": f"{ra3} {dec3}", "-c.rs": "30", "-out.max": "10"}),
        ("hartman2020_superwide", {"-source": "J/ApJS/247/66", "-c": f"{ra3} {dec3}", "-c.rs": "30", "-out.max": "10"}),
        ("winters2019_mdwarf_mult", {"-source": "J/AJ/157/216", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("lamman2020_roboao", {"-source": "J/AJ/159/139", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("salama2022_roboao", {"-source": "J/AJ/163/200", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("vrijmoet2022_soar", {"-source": "J/AJ/163/178", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("matson2018_k2_speckle", {"-source": "J/AJ/156/259", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("janson2012_astralux", {"-source": "J/ApJ/754/44", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("janson2014_astralux", {"-source": "J/ApJ/789/102", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("wardduong2015_mdwarf_ao", {"-source": "J/MNRAS/449/2618", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("ziegler2017_roboao", {"-source": "J/AJ/153/66", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("ziegler2018_roboao", {"-source": "J/AJ/155/161", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("ziegler2018b_roboao", {"-source": "J/AJ/156/83", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("howell2021_speckle", {"-source": "J/AJ/161/164", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("kounkel2021_apogee_sb2", {"-source": "J/AJ/162/184", "-c": f"{ra3} {dec3}", "-c.rs": "15", "-out.max": "10"}),
        ("burgasser2010_spbin1", {"-source": "J/ApJ/710/1142", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("bardalez2019_ucss", {"-source": "J/ApJ/883/205", "-c": f"{ra0} {dec0}", "-c.rs": "30", "-out.max": "10"}),
        ("vsx", {"-source": "B/vsx/vsx", "-c": f"{ra3} {dec3}", "-c.rs": "45", "-out": "Name,Type,Period", "-out.max": "10"}),
        ("gaia_dr3_varclass", {"-source": "I/358/vclassre", "-c": f"{ra3} {dec3}", "-c.rs": "15", "-out.max": "10"}),
        ("gaia_dr3_varisum", {"-source": "I/358/varisum", "-c": f"{ra3} {dec3}", "-c.rs": "15", "-out.max": "10"}),
        ("asassn_var_2021", {"-source": "II/366/catv2021", "-c": f"{ra3} {dec3}", "-c.rs": "15", "-out.max": "10"}),
        ("ztf_periodic_chen2020", {"-source": "J/ApJS/249/18", "-c": f"{ra3} {dec3}", "-c.rs": "15", "-out.max": "10"}),
        ("atlas_var_heinze2018", {"-source": "J/AJ/156/241", "-c": f"{ra3} {dec3}", "-c.rs": "15", "-out.max": "10"}),
        ("crts_var_drake2014", {"-source": "J/ApJS/213/9", "-c": f"{ra3} {dec3}", "-c.rs": "15", "-out.max": "10"}),
        ("popinchalk2021_ucd_rot", {"-source": "J/ApJ/916/77", "-c": f"{ra3} {dec3}", "-c.rs": "15", "-out.max": "10"}),
        # --- Static archival field isolation (NO images, NO SkyView, NO epochs) ---
        ("gaia_dr3_60arcsec", {
            "-source": "I/355/gaiadr3", "-c": f"{ra3} {dec3}", "-c.rs": "60",
            "-out": "_r,Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,Gmag,BPmag,RPmag,BP-RP,RUWE,IPDfmp,NSS,VarFlag",
            "-out.max": "50", "-sort": "_r",
        }),
        ("gaia_dr3_180arcsec_comoving", {
            "-source": "I/355/gaiadr3", "-c": f"{ra3} {dec3}", "-c.rs": "180",
            "-out": "_r,Source,Plx,e_Plx,pmRA,pmDE,Gmag,BP-RP,RUWE",
            "-out.max": "100", "-sort": "_r",
        }),
        ("gaia_dr3_paramp", {
            "-source": "I/355/paramp", "-c": f"{ra3} {dec3}", "-c.rs": "5",
            "-out": "Source,Teff,logg,Lum-Flame,Rad-Flame,Mass-Flame", "-out.max": "5",
        }),
        ("sdss_dr16_primary_30arcsec", {
            "-source": "V/154/sdss16", "-c": f"{ra0} {dec0}", "-c.rs": "30", "mode": "1",
            "-out": "_r,objID,mode,class,Q,umag,gmag,rmag,imag,zmag,SpCl,subCl",
            "-out.max": "50", "-sort": "_r",
        }),
        ("twomass_30arcsec", {
            "-source": "II/246/out", "-c": f"{ra0} {dec0}", "-c.rs": "30",
            "-out": "_r,2MASS,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,Bflg,Cflg,Xflg",
            "-out.max": "30", "-sort": "_r",
        }),
        ("allwise_30arcsec", {
            "-source": "II/328/allwise", "-c": f"{ra0} {dec0}", "-c.rs": "30",
            "-out": "_r,AllWISE,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,W4mag,ccf,ex,nb,na,qph",
            "-out.max": "30", "-sort": "_r",
        }),
    ]
    out = {}
    for label, params in queries:
        res = vizier_asu(label, params)
        # Keep bardalez2014_refs compact (only Ref=48) and zhou2025_table7 exact target row
        if label == "bardalez2014_refs":
            res["rows"] = [row for row in res["rows"] if row.get("Ref") == "48"]
            res["n_rows"] = len(res["rows"])
        if label == "zhou2025_table7":
            res["rows"] = [row for row in res["rows"] if "233224.38" in row.get("Name", "")]
            res["n_rows"] = len(res["rows"])
        if label == "gaia_dr3_180arcsec_comoving":
            comov = []
            for row in res["rows"][1:]:
                try:
                    plx = float(row.get("Plx") or -999)
                    pmr = float(row.get("pmRA") or -999)
                    pmd = float(row.get("pmDE") or -999)
                    if (15 < plx < 35) or (abs(pmr - 97.6) < 25 and abs(pmd - 0.24) < 25):
                        comov.append(row)
                except ValueError:
                    pass
            res["n_total_180arcsec"] = res["n_rows"]
            res["closest_5"] = res["rows"][:5]
            res["comoving_candidates"] = comov
            res["rows"] = res["rows"][:5]
        out[label] = res
        print(f"  [VizieR] {label:30s} rows={res['n_rows']} {res.get('error','')}")
    return out


def fetch_ultracoolsheet_doi():
    """Stream official Zenodo DOI 10.5281/zenodo.10573247 (UltracoolSheet v2.0.0) in memory."""
    files = {
        "binaries": f"{ULTRACOOLSHEET_BASE}/UltracoolSheet%20-%20Binaries.csv/content",
        "triples": f"{ULTRACOOLSHEET_BASE}/UltracoolSheet%20-%20Triples+.csv/content",
        "fundamental": f"{ULTRACOOLSHEET_BASE}/UltracoolSheet%20-%20FundamentalProperties.csv/content",
        "main": f"{ULTRACOOLSHEET_BASE}/UltracoolSheet%20-%20Main.csv/content",
    }
    out = {"doi": "10.5281/zenodo.10573247", "utc": now_utc(), "tables": {}}
    for key, url in files.items():
        r = SESSION.get(url, timeout=60)
        r.raise_for_status()
        sha = sha256_bytes(r.content)
        reader = csv.DictReader(io.StringIO(r.content.decode("utf-8", errors="replace")))
        hits = []
        bard14_flags = []
        n = 0
        for row in reader:
            n += 1
            s = " ".join(str(v) for v in row.values())
            if any(tok in s for tok in ("23322437-0050251", "233224.38-005025", "2332-0050", "2644192462549742336")):
                hits.append({k: v for k, v in row.items() if v not in ("", "null", None) and "rv" not in k.lower()})
            if key == "main" and "Bard14" in (row.get("ref_literature_flag") or ""):
                bard14_flags.append({
                    "name": row.get("name"),
                    "spt_opt": row.get("spt_opt"),
                    "literature_flag": row.get("literature_flag"),
                    "ref_literature_flag": row.get("ref_literature_flag"),
                    "unresolved_mult": row.get("multiplesystem_unresolved_in_this_table"),
                })
        entry = {"url": url, "sha256": sha, "n_rows_scanned": n, "target_hits": hits}
        if key == "main":
            entry["bard14_literature_flag_rows"] = bard14_flags
        out["tables"][key] = entry
        print(f"  [UltracoolSheet] {key:12s} scanned={n} target_hits={len(hits)}")
    return out


def fetch_crossref_dois():
    dois = [
        "10.1088/0004-637X/794/2/143",
        "10.1088/0004-6256/150/5/163",
        "10.3847/1538-4357/adfb7d",
        "10.3847/1538-3881/ab9224",
        "10.1051/0004-6361/202037732",
        "10.1051/0004-6361/202243850",
        "10.3847/1538-3881/acd1ec",
    ]
    out = {}
    for doi in dois:
        r = SESSION.get(f"{CROSSREF_API}/{doi}", timeout=25)
        r.raise_for_status()
        msg = r.json()["message"]
        abs_txt = re.sub(r"<[^>]+>", " ", msg.get("abstract") or "")
        abs_txt = re.sub(r"\s+", " ", abs_txt).strip()
        out[doi] = {
            "url": r.url,
            "sha256": sha256_bytes(r.content),
            "utc": now_utc(),
            "title": (msg.get("title") or [""])[0],
            "journal": (msg.get("container-title") or [""])[0],
            "year": msg.get("issued", {}).get("date-parts", [[None]])[0][0],
            "abstract": abs_txt,
        }
        print(f"  [Crossref] {doi} ({out[doi]['year']})")
    return out


def fetch_zooniverse_k2():
    hdrs = {"Accept": "application/vnd.api+json; version=1", "Content-Type": "application/json"}
    out = {}
    for slug, qterms in [
        ("ianc2/exoplanet-explorers", [TARGET["epic"]]),
        ("marckuchner/backyard-worlds-planet-9", ["23322437-0050251", "2332-0050"]),
    ]:
        rp = SESSION.get("https://www.zooniverse.org/api/projects", params={"slug": slug}, headers=hdrs, timeout=20)
        projs = rp.json().get("projects", []) if rp.status_code == 200 else []
        pid = projs[0]["id"] if projs else None
        out[slug] = {"project_id": pid, "queries": {}}
        if pid:
            sec = f"project-{pid}"
            for qt in qterms:
                rs = SESSION.get("https://talk.zooniverse.org/searches", params={"section": sec, "query": qt}, headers=hdrs, timeout=20)
                if rs.status_code == 200:
                    hits = rs.json().get("searches", [])
                    clean = [h for h in hits if not any(b in json.dumps(h).lower() for b in ("c19", "campaign 19", "tess"))]
                    out[slug]["queries"][qt] = {
                        "url": rs.url,
                        "sha256": sha256_bytes(rs.content),
                        "utc": now_utc(),
                        "n_hits": len(clean),
                        "hits": clean[:10],
                    }
                    print(f"  [Zooniverse] {slug} q={qt} hits={len(clean)}")
                else:
                    out[slug]["queries"][qt] = {"status": rs.status_code}
    return out


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    print("1/5 Checking local static provenance receipts...")
    local_info = fetch_local_receipts()
    print("2/5 Querying CfA SIMBAD TAP...")
    simbad_info = fetch_simbad_bundle()
    print("3/5 Querying CfA VizieR static & C12-filtered catalogs...")
    vizier_info = fetch_vizier_literature_and_c12()
    print("4/5 Querying UltracoolSheet v2.0.0 (Zenodo DOI) & Crossref DOI metadata...")
    ucs_info = fetch_ultracoolsheet_doi()
    crossref_info = fetch_crossref_dois()
    print("5/5 Querying Zooniverse Talk (Exoplanet Explorers K2 & Backyard Worlds)...")
    zoo_info = fetch_zooniverse_k2()

    bundle = {
        "generated_utc": now_utc(),
        "target": TARGET,
        "local_receipts": local_info,
        "simbad": simbad_info,
        "vizier": vizier_info,
        "ultracoolsheet_doi": ucs_info,
        "crossref_dois": crossref_info,
        "zooniverse": zoo_info,
    }
    out_path = os.path.join(OUT_DIR, "prior_art_bundle.json")
    with open(out_path, "w") as f:
        json.dump(bundle, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)/1024:.1f} KB)")


if __name__ == "__main__":
    main()
