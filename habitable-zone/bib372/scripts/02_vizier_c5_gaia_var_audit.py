#!/usr/bin/env python3
"""
Step 2: Schema-gated, server-side C5-filtered CfA VizieR & live AAVSO VSX audit for
EPIC 211407372 + nearby stars + static metadata for PH DPH00019on star EPIC 211732823
+ live C5 positive control K2-95 (EPIC 211916756).

Strict compliance:
- Works exclusively under ./bib372; strictly relative paths; single worker; python3 -B
- Fully blind to ALL later K2 campaigns (C6-C19, esp. C18) and ALL TESS data/exposures/predictions/calendars
- ZERO arxiv.org, OpenAlex, ESA TAP, NASA Exoplanet Archive, ExoFOP, MAST
- ZERO fluxes, images, spectra, cadence measurements, individual or cataloged RVs, or target/neighbor event series
- Every multi-campaign K2 table is server-side filtered strictly to Campaign 5 AND client-side verified
- All non-C5/non-K2 catalogs use explicit non-epoch, non-RV, non-TESS -out allowlists
"""
import json
import math
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib372/data", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "openalex.org",
    "gea.esac.esa.int",
    "exoplanetarchive.ipac.caltech.edu",
    "exofop.ipac.caltech.edu",
    "mast.stsci.edu",
    "archive.stsci.edu",
)

BANNED_CATALOGS = (
    "J/AJ/162/259/table2",  # Zink+2021 coverage table
    "J/ApJ/926/191",        # Zinn+2022 K2 GAP
    "J/AJ/156/277/table5",  # Livingston+2018 C5+C16 mixed
    "J/ApJ/839/92/table12", # Rebull+2017 RVs
    "J/ApJ/879/100",        # Douglas+2019 mixes C5 & C18
    "J/AJ/161/164",         # Howell+2021 TESS TOIs
    "J/ApJS/258/16",        # Prsa+2022 TESS EBs
    "J/ApJS/254/39",        # Guerrero+2021 TOIs
    "J/AJ/161/273",         # Olmschenk+2021 TESS
    "J/MNRAS/498/1726",     # Montalto+2020 TESS
    "J/MNRAS/529/1802",     # Doyle+2024 TESS
    "J/AJ/170/287",         # ExoMiner++ TESS
)

# Strip any RV, spectra, TESS, later-campaign, or non-C5 event/epoch columns
FORBIDDEN_COL_RE = re.compile(
    r"(?:^rv$|^e_rv$|^n_rv$|^o_rv$|^rv\d+$|^e_rv\d+$|^vrad$|^rvel$|dr2rv|rvtemp|rvgof|rvamp|rvtdur|"
    r"c16|c18|c19|tess|sector|nsector|toi|"
    r"tperi|timeref|timeg|timebp|timerp|timerange|tstart|tstop|cstart|cstop|^date$|^upload$)",
    re.IGNORECASE,
)

NON_C5_EPOCH_RE = re.compile(
    r"(?:^t0$|^e_t0$|^E_t0$|^t_0$|^tc$|epoch|bjd|bkjd|hjd|mjd|btjd|^time$|^t1$)",
    re.IGNORECASE,
)


def http_get(url, timeout=22):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED: {url}"}
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "bib372-audit/1.0 (static-metadata-only; C5-only; no-TESS)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return {"ok": True, "status": r.status, "text": r.read(2_500_000).decode("utf-8", errors="replace")}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "error": f"HTTP {e.code}: {e.reason}"}
    except Exception as e:
        return {"ok": False, "status": 0, "error": str(e)}


def parse_vizier_tsv(text):
    tables = []
    cur_t, cur_h, cur_r, skip_u = None, None, [], False
    for line in text.splitlines():
        if line.startswith("#Title:") or line.startswith("#Table:") or line.startswith("#RESOURCE"):
            if cur_h is not None:
                tables.append({"table": cur_t, "rows": cur_r})
                cur_h, cur_r = None, []
            if line.startswith("#Table:") or line.startswith("#RESOURCE"):
                cur_t = line.strip()
            continue
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if cur_h is None:
            cur_h = [p.strip() for p in parts]
            skip_u = True
            continue
        if set(line.replace("\t", "").strip()) <= {"-"}:
            skip_u = False
            continue
        if skip_u:
            skip_u = False
            if not any(re.search(r"\d+\.\d+", p) for p in parts[:3]):
                continue
        cur_r.append(dict(zip(cur_h, [p.strip() for p in parts])))
    if cur_h is not None:
        tables.append({"table": cur_t, "rows": cur_r})
    return tables


def sanitize_row(row, c5_only=False, allow_c5_epoch=False):
    clean = {}
    for k, v in row.items():
        ks = str(k).strip()
        vs = str(v).strip()
        if FORBIDDEN_COL_RE.search(ks):
            continue
        if (not allow_c5_epoch) and NON_C5_EPOCH_RE.search(ks):
            continue
        kl = ks.lower()
        if c5_only and kl in ("camp", "campaign", "c", "k2c", "cnum", "cam", "field"):
            nums = re.findall(r"\d+", vs)
            if nums and any(int(x) != 5 for x in nums):
                return None
        clean[ks] = vs
    return clean


def vizier_query(source, params, host="https://vizier.cfa.harvard.edu", c5_only=False, allow_c5_epoch=False):
    for b in BANNED_CATALOGS:
        if source.startswith(b):
            return {"ok": False, "error": f"BLOCKED banned catalog: {source}"}
    q = {"-source": source, "-out.max": "80"}
    q.update(params)
    url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
    res = http_get(url, timeout=22)
    if not res.get("ok"):
        return {"ok": False, "source": source, "error": res.get("error")}
    txt = res["text"]
    if txt.lstrip().startswith("Content-Type:"):
        return {"ok": False, "source": source, "error": "vizier_non_tsv_response"}
    tables = parse_vizier_tsv(txt)
    kept = []
    tot = 0
    dropped = 0
    for tb in tables:
        tname = tb["table"] or source
        if any(b in tname for b in BANNED_CATALOGS):
            continue
        crows = []
        for rw in tb["rows"]:
            srw = sanitize_row(rw, c5_only=c5_only, allow_c5_epoch=allow_c5_epoch)
            if srw is None:
                dropped += 1
            else:
                crows.append(srw)
        if crows:
            tot += len(crows)
            kept.append({"table": tname, "n_rows": len(crows), "rows": crows[:50]})
    return {
        "ok": True,
        "host": host,
        "source": source,
        "n_rows": tot,
        "non_c5_dropped": dropped,
        "tables": kept,
    }


def angular_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_s = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_s)))) * 3600.0


def sanitize_vsx_obj(obj):
    allowed = {
        "Name", "OID", "AUID", "Constellation", "VariabilityType", "Category",
        "MaxMag", "MinMag", "Period", "RA2000", "Declination2000",
        "Distance", "Discoverer", "SpectralType",
    }
    return {k: v for k, v in obj.items() if k in allowed}


def run_c5_positive_control(host):
    """Verify C5 VizieR queries live using K2-95 (EPIC 211916756, RA=129.362735, Dec=+18.976673)."""
    c30 = {"-c": "129.362735 +18.976673", "-c.rs": "30", "-out.add": "_r", "-sort": "_r"}
    checks = [
        ("Zink2020_C5_t3", "J/AJ/159/154/table3", {**c30, "-out": "_r,EPIC,Period,Rp,t0"}, True, True),
        ("Kruse2019_C5_t7", "J/ApJS/244/11/table7", {**c30, "C": "5", "-out": "_r,EPIC,C,Per,Dur,t0"}, True, True),
        ("Zink2021_C5_t1", "J/AJ/162/259/table1", {**c30, "CAMP": "5", "-out": "_r,EPIC,CAMP,Per,Rad,Score"}, True, False),
        ("HU2020_C5_t3", "J/ApJS/247/28/table3", {**c30, "Camp": "5", "-out": "_r,EPIC,Camp,Per,Rp/R*"}, True, False),
        ("HU2025_C5_t6", "J/AJ/170/183/table6", {**c30, "Camp": "5", "-out": "_r,EPIC,Camp,Per,Rad,Score"}, True, False),
        ("Petigura2018_C5_t1", "J/AJ/155/21/table1", {**c30, "Camp": "5", "-out": "_r,Camp,K2OI,Per,T0"}, True, True),
        ("Rizzuto2017_C5", "J/AJ/154/224/Transit", {**c30, "-out": "_r,EPIC,Per,T0,Depth,Prot"}, True, True),
        ("Rampalli2021_C5_only", "J/ApJ/921/167/table3", {**c30, "-out": "_r,EPIC,C5Prot,C5Clean,C5Q"}, True, False),
        ("GaiaDR3_static", "I/355/gaiadr3", {**c30, "-out": "_r,Source,Gmag,Plx,RUWE,NSS"}, False, False),
    ]
    out = {}
    for lbl, cat, params, c5o, ace in checks:
        r = vizier_query(cat, params, host=host, c5_only=c5o, allow_c5_epoch=ace)
        out[lbl] = {"ok": r.get("ok"), "n_rows": r.get("n_rows", 0), "row0": (r.get("tables", [{}])[0].get("rows", [None])[0] if r.get("tables") else None)}
        print(f"  [CTRL K2-95] {lbl:22s}: ok={r.get('ok')} n={r.get('n_rows', 0)}", flush=True)
        time.sleep(0.06)
    return out


def main():
    d0 = json.load(open("bib372/data/00_target_and_schemas.json"))
    sr = d0["target"]["static_row"]
    host = d0["selected_primary_mirror"]
    ra16, dec16 = float(sr["ra16"]), float(sr["dec16"])
    epic, tic, gaia = sr["epic"], sr["tid"], sr["Gaia"]
    plx_t, pmra_t, pmdec_t = float(sr["plx"]), float(sr["pmra"]), float(sr["pmdec"])

    c15 = {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "15", "-out.add": "_r", "-sort": "_r"}
    c30 = {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "30", "-out.add": "_r", "-sort": "_r"}
    c60 = {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "60", "-out.add": "_r", "-sort": "_r"}
    c120 = {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "120", "-out.add": "_r", "-sort": "_r"}
    c180 = {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "180", "-out.add": "_r", "-sort": "_r"}
    c300 = {"-c": f"{ra16:.7f} {dec16:+.7f}", "-c.rs": "300", "-out.add": "_r", "-sort": "_r"}

    print("=== Step 2: C5 Positive Control (K2-95) ===", flush=True)
    ctrl = run_c5_positive_control(host)

    res = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Schema-gated, server-side C5-filtered CfA VizieR & AAVSO VSX; blind to C6-C19 (esp. C18) and all TESS data; zero RVs/spectra/images/fluxes/event-series",
        "vizier_host": host,
        "positive_control_k2_95": ctrl,
        "static_and_gaia_dr3": {},
        "k2_c5_surveys": {},
        "kinematics_clusters_binaries": {},
        "ground_variability_eb": {},
        "activity_uv_xray_imaging": {},
        "aavso_vsx_live_300arcsec": {},
        "gaia_neighbor_analysis": {},
        "comparison_epic_211732823_static": {},
    }

    print("\n=== 1. Static Cross-IDs & Gaia DR3 (strictly non-RV, non-epoch) ===", flush=True)
    gaia_cols = "_r,Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,Gmag,BP-RP,RUWE,epsi,sepsi,IPDfmp,IPDgofha,VarFlag,NSS,QSO,Gal,Teff,logg,[Fe/H],Dist"
    static_cats = [
        ("EPIC_IV34_exact", "IV/34/epic", {"ID": epic, "-out": "ID,RAJ2000,DEJ2000,Kpmag,2MASS,UCAC,SDSS,HIP,TYC,Teff,logg,Rad,Mass,Dist,mType"}),
        ("Huber2016_EPIC_30", "J/ApJS/224/2/table5", {**c30, "-out": "_r,EPIC,Teff,logg,[Fe/H],Rad,Mass,Dist,Kpmag"}),
        ("TIC82_exact", "IV/39/tic82", {"TIC": tic, "-out": "TIC,GAIA,2MASS,WISEA,UCAC4,APASS,objID,Tmag,Gmag,Kmag,Jmag,Hmag,Rcont,Teff,Rad,Mass,Lum,d,Disp"}),
        ("TIC82_60", "IV/39/tic82", {**c60, "-out": "_r,TIC,GAIA,2MASS,Tmag,Gmag,Rcont,Teff,Rad,Mass,Plx"}),
        ("2MASS_PSC_15", "II/246/out", {**c15, "-out": "_r,2MASS,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg"}),
        ("AllWISE_15", "II/328/allwise", {**c15, "-out": "_r,AllWISE,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,W4mag,ccf,var"}),
        ("UCAC4_15", "I/322A/out", {**c15, "-out": "_r,UCAC4,f.mag,pmRA,pmDE,Bmag,Vmag,gmag,rmag,imag"}),
        ("APASS_DR9_15", "II/336/apass9", {**c15, "-out": "_r,RAJ2000,DEJ2000,Vmag,Bmag,g'mag,r'mag,i'mag,nobs"}),
        ("SDSS_DR16_15", "V/154/sdss16", {**c15, "-out": "_r,objID,class,clean,umag,gmag,rmag,imag,zmag"}),
        ("LSPM_North_30", "I/298/lspm_n", {**c30, "-out": "_r,LSPM,LHS,NLTT,pmRA,pmDE,Vmag,Jmag,Kmag"}),
        ("USNO_B1_15", "I/284/out", {**c15, "-out": "_r,USNO-B1.0,pmRA,pmDE,B1mag,R1mag,B2mag,R2mag,Imag"}),
        ("GaiaDR3_static_60", "I/355/gaiadr3", {**c60, "-out": gaia_cols}),
        ("GaiaDR3_static_300_comoving", "I/355/gaiadr3", {**c300, "-out.max": "250", "-out": "_r,Source,Plx,e_Plx,pmRA,pmDE,Gmag,BP-RP,RUWE,NSS,VarFlag"}),
        ("GaiaDR3_NSS_tbooc_60", "I/357/tbooc", {**c60, "-out": "_r,Source,NSSmodel,Per,e_Per,ecc,GoF,Signi"}),
        ("GaiaDR3_NSS_tboeb_60", "I/357/tboeb", {**c60, "-out": "_r,Source,NSSmodel,Per,e_Per,ecc,inc"}),
        ("GaiaDR3_NSS_tbosb1_60", "I/357/tbosb1", {**c60, "-out": "_r,Source,NSSmodel,Per,e_Per,ecc,GoF,Signi"}),
        ("GaiaDR3_varisum_180", "I/358/varisum", {**c180, "-out": "_r,Source,Gmagmean,dGmag,inEB,inRotMod,inPlanTrans,inShortTS"}),
        ("GaiaDR3_vclassre_180", "I/358/vclassre", {**c180, "-out": "_r,Source,Classifier,Class,ClassSc"}),
        ("GaiaDR3_veb_180", "I/358/veb", {**c180, "-out": "_r,Source,Rank,Freq,e_Freq,magModRef,ModelType"}),
        ("GaiaDR3_vpltrans_180", "I/358/vpltrans", {**c180, "-out": "_r,Source,PerTrans,DepthTrans,DurTrans,Nintransit"}),
        ("GaiaDR3_vrm_180", "I/358/vrm", {**c180, "-out": "_r,Source,NSeg,Prot,e_Prot,AIGmax"}),
        ("GaiaDR3_vst_180", "I/358/vst", {**c180, "-out": "_r,Source,Ampl,Freq,Variogram"}),
    ]
    for lbl, cat, params in static_cats:
        r = vizier_query(cat, params, host=host, c5_only=False, allow_c5_epoch=False)
        res["static_and_gaia_dr3"][lbl] = r
        if r.get("n_rows", 0) > 0 and lbl not in ("GaiaDR3_static_300_comoving",):
            print(f"  [STATIC] {lbl:26s}: {r['n_rows']} row(s) -> {r['tables'][0]['rows'][0]}", flush=True)
        time.sleep(0.06)

    # Analyze Gaia DR3 neighbors <=30", <=60", and co-moving candidates <=300"
    g300 = res["static_and_gaia_dr3"]["GaiaDR3_static_300_comoving"]
    g_rows = [rw for tb in g300.get("tables", []) for rw in tb["rows"]]
    nb30, nb60, comoving = [], [], []
    for rw in g_rows:
        if str(rw.get("Source", "")).strip() == gaia:
            continue
        try:
            sep = float(rw.get("_r", 999))
        except Exception:
            continue
        if sep <= 30.0:
            nb30.append(rw)
        if sep <= 60.0:
            nb60.append(rw)
        try:
            plx = float(rw.get("Plx"))
            pmr = float(rw.get("pmRA"))
            pmd = float(rw.get("pmDE"))
            dpm = math.hypot(pmr - pmra_t, pmd - pmdec_t)
            if abs(plx - plx_t) <= 2.5 and dpm <= 15.0:
                comoving.append({**rw, "dPM_mas_yr": round(dpm, 2), "dPlx_mas": round(plx - plx_t, 3)})
        except Exception:
            pass
    res["gaia_neighbor_analysis"] = {
        "n_total_300arcsec": len(g_rows),
        "n_neighbors_30arcsec": len(nb30),
        "n_neighbors_60arcsec": len(nb60),
        "neighbors_30arcsec": nb30,
        "neighbors_60arcsec": nb60,
        "comoving_candidates_300arcsec": comoving,
    }
    print(f"  [GAIA NEIGHBORS] <=30\": {len(nb30)} | <=60\": {len(nb60)} | co-moving <=300\": {len(comoving)}", flush=True)
    for nb in nb30[:5]:
        print(f"    nb<=30\": sep={nb.get('_r')}\" Source={nb.get('Source')} G={nb.get('Gmag')} Plx={nb.get('Plx')} pm=({nb.get('pmRA')},{nb.get('pmDE')}) RUWE={nb.get('RUWE')} Var={nb.get('VarFlag')}", flush=True)

    print("\n=== 2. K2 Campaign 5 ONLY Planet, EB, Rotation & Flare Surveys ===", flush=True)
    k2_c5_cats = [
        ("Barros2016_C5_t3", "J/A+A/594/A100/table3", {**c120, "-out": "_r,Epic,mag,Per,Epoch,Depth,T1-4,Sec,Gra"}, True, True),
        ("Barros2016_C5_t5", "J/A+A/594/A100/table5", {**c120, "-out": "_r,Epic,mag,Per,Epoch,Depth,T1-4,Sec,Gra"}, True, True),
        ("Petigura2018_C5_t1", "J/AJ/155/21/table1", {**c120, "Camp": "5", "-out": "_r,Camp,K2OI,Kpmag,Per,e_Per,T0,Rp/R*,T14"}, True, True),
        ("Petigura2018_C5_t2", "J/AJ/155/21/table2", {**c120, "Camp": "5", "-out": "_r,Camp,EPIC,Kpmag,Teff,log(g),M*,R*"}, True, False),
        ("Mayo2018_Planets_120", "J/AJ/155/136/Planets", {**c120, "-out": "_r,K2,EPIC,Per,e_Per,T0,Rp/R*,Disp"}, True, True),
        ("Mayo2018_table1_120", "J/AJ/155/136/table1", {**c120, "-out": "_r,EPIC,Filter,Inst"}, True, False),
        ("Livingston2018_t1_120", "J/AJ/156/277/table1", {**c120, "-out": "_r,EPIC,Pl,Teff,M*,R*,GO"}, True, False),
        ("Livingston2018_t23_C5", "J/AJ/156/277/table23", {**c120, "Field": "5", "-out": "_r,Cand,Field,Name,Per,T0,Rp/R*"}, True, True),
        ("Kruse2019_C5_t7", "J/ApJS/244/11/table7", {**c120, "C": "5", "-out": "_r,EPIC,m_EPIC,C,Per,e_Per,t0,Dur,Depth,Rp/R*"}, True, True),
        ("Kruse2019_C5_t9", "J/ApJS/244/11/table9", {**c120, "C": "5", "-out": "_r,EPIC,m_EPIC,C,Per,e_Per,t0,Dur,Depth,Rp/R*"}, True, True),
        ("Zink2020_C5_t1_searched", "J/AJ/159/154/table1", {**c30, "-out": "_r,EPIC,Np,CDPP10,CDPP20,CDPP30,CDPP50"}, True, False),
        ("Zink2020_C5_t3_cands", "J/AJ/159/154/table3", {**c120, "-out": "_r,EPIC,m_EPIC,Period,e_Period,Rp/R*,Rp,t0,tDur"}, True, True),
        ("Zink2021_C5_t1", "J/AJ/162/259/table1", {**c120, "CAMP": "5", "-out": "_r,EPIC,CAMP,CAND,MUTI,Score,Per,e_Per,Ratio,Rad"}, True, False),
        ("Dattilo2019_C5_t3", "J/AJ/157/169/table3", {**c120, "Camp": "5", "-out": "_r,EPIC,Num,Per,Dur,Label,Camp,Rp/R*"}, True, False),
        ("Dressing2017_AJ154_t1", "J/AJ/154/207/table1", {**c120, "-out": "_r,EPIC,Tel,Inst,Filt,Comp,Dmag,Sep,Cont"}, True, False),
        ("Dressing2017_AJ154_t3", "J/AJ/154/207/table3", {**c120, "-out": "_r,EPIC,K2OI,Old-disp,New-disp,Comp,Per-K2SFF"}, True, False),
        ("Dressing2017_ApJ836_C5", "J/ApJ/836/167/table3", {**c120, "Camp": "5", "-out": "_r,EPIC,Inst,SpT,Camp,Teff,logg"}, True, False),
        ("Dressing2017_ApJ836_lm_C5", "J/ApJ/836/167/lowmass", {**c120, "Camp": "5", "-out": "_r,EPIC,Camp,Inst,SpT,Teff,Rad"}, True, False),
        ("Dressing2019_C5_t2", "J/AJ/158/87/table2", {**c120, "Camp": "5", "-out": "_r,EPIC,K2,SpType,Camp,Kpmag,Speckle,AO,EB,Nearby"}, True, False),
        ("Dressing2019_C5_t7", "J/AJ/158/87/table7", {**c120, "Camp": "5", "-out": "_r,EPIC,K2,SpType,Camp,Kpmag,Speckle,AO,Nearby"}, True, False),
        ("HU2020_C5_t1", "J/ApJS/247/28/table1", {**c30, "Camp": "5", "-out": "_r,Np,EPIC,Camp,Teff,Rstar,Mstar,Kpmag"}, True, False),
        ("HU2020_C5_t3", "J/ApJS/247/28/table3", {**c120, "Camp": "5", "-out": "_r,EPIC,Camp,Per,e_Per,E_Per,Rp/R*,r_Per"}, True, False),
        ("HU2025_C5_t5", "J/AJ/170/183/table5", {**c30, "Camp": "5", "-out": "_r,EPIC,Camp,Np,Teff,Rad,Mass,Kpmag"}, True, False),
        ("HU2025_C5_t6", "J/AJ/170/183/table6", {**c120, "Camp": "5", "-out": "_r,EPIC,Camp,Per,e_Per,Rad,Score"}, True, False),
        ("HU2025_C5_t7", "J/AJ/170/183/table7", {**c120, "Camp": "5", "-out": "_r,EPIC,Camp,Per,e_Per,Rad,Score"}, True, False),
        ("Rizzuto2017_C5_t2", "J/AJ/154/224/table2", {**c60, "-out": "_r,ID,EPIC,Gmag,Ksmag,Pmemb,l_Prot"}, True, False),
        ("Rizzuto2017_C5_Transit", "J/AJ/154/224/Transit", {**c120, "-out": "_r,Pipeline,EPIC,ID,Per,T0,Depth,Prot,Com"}, True, True),
        ("Libralato2016_C5_t4", "J/MNRAS/463/1780/table4", {**c120, "-out": "_r,ID,K2ch,Kpmag,Per,Flag,Ref,Name"}, True, False),
        ("Rebull2017_C5_t1", "J/ApJ/839/92/table1", {**c60, "-out": "_r,EPIC,OName,PPer,SPer,TPer,QPer,DD"}, True, False),
        ("Douglas2017_C5_t1", "J/ApJ/842/83/table1", {**c60, "-out": "_r,Name,EPIC,ProtA,ProtD,ProtS,ProtK,Prot"}, True, False),
        ("Douglas2017_C5_t2", "J/ApJ/842/83/table2", {**c60, "-out": "_r,Name,EPIC,2MASS,Binary,Triple"}, True, False),
        ("Rampalli2021_C5_only", "J/ApJ/921/167/table3", {**c60, "-out": "_r,EPIC,Gaia,OName,C5Prot,C5PLS,C5SProt,C5Clean,C5Q,C5Rvar"}, True, False),
        ("Stauffer2018_C5_t4", "J/AJ/156/275/table4", {**c60, "-out": "_r,EPIC,P1,P2,Mass,Disk"}, True, False),
        ("ReinholdHekker2020_C5", "J/A+A/635/A43/table2", {**c60, "Campaign": "5", "-out": "_r,EPIC,Campaign,Teff,Prot,e_Prot,HPeak,Rvar,Kpmag"}, True, False),
        ("Ilin2021_C5_stars", "J/A+A/645/A42/stars", {**c60, "Campaign": "5", "-out": "_r,ID,Campaign,Flares,Pmemb,Teff"}, True, False),
        ("Raetz2020_C5_flares", "J/A+A/637/A22/tableb", {**c60, "Campaign": "5", "-out": "_r,EPIC,Campaign,Kpmag,Rs,Ms,Prot,Nflares"}, True, False),
        ("Stelzer2016_C5_rot", "J/MNRAS/463/1844/table1", {**c60, "Campaign": "5", "-out": "_r,EPIC,Campaign,CNS-name,Kpmag"}, True, False),
    ]
    for lbl, cat, params, c5o, ace in k2_c5_cats:
        r = vizier_query(cat, params, host=host, c5_only=c5o, allow_c5_epoch=ace)
        res["k2_c5_surveys"][lbl] = r
        if r.get("n_rows", 0) > 0:
            print(f"  [K2 C5 HIT] {lbl:26s}: {r['n_rows']} row(s) -> {r['tables'][0]['rows'][:2]}", flush=True)
        time.sleep(0.06)

    print("\n=== 3. Kinematics, Open Clusters, Moving Groups & Wide Binaries ===", flush=True)
    kin_cats = [
        ("ElBadry2021_widebin_60", "J/MNRAS/506/2269/catalog", {**c60, "-out": "_r,Source1,Source2,pairdistance,sep_AU,R_chance_align,Gmag1,Gmag2"}),
        ("Kervella2022_CPM_60", "J/A+A/657/A7/tablea3", {**c60, "-out": "_r,T,EDR3-Parent,EDR3-Source,Name,Gmag,Kmag"}),
        ("GCNS_2021_30", "J/A+A/649/A6/table1c", {**c30, "-out": "_r,GaiaEDR3,Plx,pmRA,pmDE,Gmag,RPmag,GCNSprob"}),
        ("Bioverse_HU2023_60", "J/AJ/165/267/table1", {**c60, "-out": "_r,Gaia,2MASS,Name,Gmag,SpT,Teff,Rad,Mass,Dist"}),
        ("CantatGaudin2018_OC_60", "J/A+A/618/A93/members", {**c60, "-out": "_r,Source,Cluster,proba,Gmag,plx,pmRA,pmDE"}),
        ("CantatGaudin2020_OC_60", "J/A+A/640/A1/nodup", {**c60, "-out": "_r,GaiaDR2,Cluster,proba,Gmag,Plx,pmRA*,pmDE"}),
        ("HuntReffert2023_OC_60", "J/A+A/673/A114/members", {**c60, "-out": "_r,Name,GaiaDR3,Prob,Gmag"}),
        ("GodoyRivera2021_OC_60", "J/ApJS/257/46/table2", {**c60, "-out": "_r,Cluster,GaiaDR2,Gmag,Pmemb,Class,FlagMT"}),
        ("Long2023_OC_60", "J/ApJS/268/30/table5", {**c60, "-out": "_r,Cl,Gaia,RUWE,Prob,BinPhot,BinRUWE,r_SB"}),
        ("KounkelCovey2019_60", "J/AJ/158/77/table1", {**c60, "-out": "_r,Source,Gmag,Teff,Age,Dist,Theia"}),
        ("BANYAN_Gagne2018_60", "J/ApJ/856/23/table5", {**c60, "-out": "_r,Assoc,Main,SpT,pmRA,pmDE"}),
        ("WDS_visualbin_60", "B/wds/wds", {**c60, "-out": "_r,WDS,Disc,Comp,Obs1,Obs2,Nobs,pa1,pa2,sep1,sep2,mag1,mag2"}),
    ]
    for lbl, cat, params in kin_cats:
        r = vizier_query(cat, params, host=host, c5_only=False, allow_c5_epoch=False)
        res["kinematics_clusters_binaries"][lbl] = r
        if r.get("n_rows", 0) > 0:
            print(f"  [KIN/BIN HIT] {lbl:26s}: {r['n_rows']} row(s) -> {r['tables'][0]['rows'][:2]}", flush=True)
        time.sleep(0.06)

    print("\n=== 4. Ground-Based Historical Variability / EB / Rotation (NO TESS, NO time series!) ===", flush=True)
    var_cats = [
        ("VSX_vizier_300", "B/vsx/vsx", {**c300, "-out": "_r,OID,Name,V,RAJ2000,DEJ2000,Type,max,min,l_Period,Period,u_Period"}),
        ("GCVS_300", "B/gcvs/gcvs_cat", {**c300, "-out": "_r,GCVS,VarType,magMax,Min1,Period"}),
        ("ASASSN_var_180", "II/366/catv2021", {**c180, "-out": "_r,ASASSN-V,OName,Vmag,Amp,Per,Type,Prob"}),
        ("ZTF_Chen2020_180", "J/ApJS/249/18/table2", {**c180, "-out": "_r,ID,Per,gmag,rmag,Per-g,Per-r,Type"}),
        ("ZTF_Arevalo2026_60", "J/A+A/705/A247/catalog", {**c60, "-out": "_r,OID,magMean,Pvar,Std,predInitClass,predInitClassProb,predVarClass,predVarClassProb,predClass,predClassProb"}),
        ("ATLAS_Heinze2018_180", "J/AJ/156/241/table4", {**c180, "-out": "_r,ATOID,fp-LSper,fp-lngfitper,CLASS,P_var"}),
        ("CRTS_Drake2014_180", "J/ApJS/213/9/table3", {**c180, "-out": "_r,CRTS,Per,Vamp,Cl,f_Cl"}),
        ("LINEAR_Palaversa2013_180", "J/AJ/146/101/variables", {**c180, "-out": "_r,LINEAR,Period,Amp,mag,LCtype"}),
        ("NSVS_Hoffman2009_180", "J/AJ/138/466/variables", {**c180, "-out": "_r,Vcl,Obj,Per,mROTSE,Amp"}),
        ("SuperWASP_Norton2011_180", "J/A+A/528/A90/table1", {**c180, "-out": "_r,1SWASP,Per,Vmag,min1,min2,OName"}),
        ("KELT_Oelkers2018_var_120", "J/AJ/155/39/Variables", {**c120, "-out": "_r,2MASS,TIC,Vmag,Per,Amp,Type"}),
        ("KELT_Oelkers2018_rot_120", "J/AJ/155/39/table6", {**c120, "-out": "_r,2MASS,TIC,Vmag,Teff,Prot,FAP"}),
        ("MEarth_Newton2016_60", "J/ApJ/821/93/table1", {**c60, "-out": "_r,Type,2MASS,LSPM,Prot,Amp,Grade"}),
        ("MEarth_Newton2018_60", "J/AJ/156/217/table1", {**c60, "-out": "_r,Type,2MASS,LSPM,Prot,Amp,Grade"}),
        ("HATNet_Hartman2011_180", "J/AJ/141/166/vars", {**c180, "-out": "_r,HAT,Vmag,Per,Amp,Class"}),
    ]
    for lbl, cat, params in var_cats:
        r = vizier_query(cat, params, host=host, c5_only=False, allow_c5_epoch=False)
        res["ground_variability_eb"][lbl] = r
        if r.get("n_rows", 0) > 0:
            print(f"  [VAR HIT] {lbl:26s}: {r['n_rows']} row(s) -> {r['tables'][0]['rows'][:2]}", flush=True)
        time.sleep(0.06)

    print("\n=== 5. Published Activity (UV / X-ray / Chromospheric) & High-Res Imaging Metadata (NO images/spectra/RVs!) ===", flush=True)
    act_cats = [
        ("GALEX_GUVcat_AIS_30", "II/335/galex_ais", {**c30, "-out": "_r,objid,FUVmag,e_FUVmag,NUVmag,e_NUVmag"}),
        ("ROSAT_2RXS_60", "J/A+A/588/A103/cat2rxs", {**c60, "-out": "_r,2RXS,ExiML,CRate,e_CRate"}),
        ("eROSITA_eRASS1_30", "J/A+A/682/A34/erass1-m", {**c30, "-out": "_r,IAUName,DetLike0,MLFlux1,e_MLFlux1,Ext"}),
        ("XMM_4XMM_DR13_30", "IX/69/xmm4d13s", {**c30, "-out": "_r,4XMM,srcML,Flux8,e_Flux8"}),
        ("SDSS_West2011_Mdwarf_30", "J/AJ/141/97/catalog", {**c30, "-out": "_r,ObjID,SpT,Active,EWHa,e_EWHa"}),
        ("Matson2018_K2_speckle_C5", "J/AJ/156/259/table1", {**c120, "K2C": "5", "-out": "_r,Planet,Sep,PA,Dgmag,K2C,PriDR2,SecDR2"}),
    ]
    for lbl, cat, params in act_cats:
        c5o = (lbl == "Matson2018_K2_speckle_C5")
        r = vizier_query(cat, params, host=host, c5_only=c5o, allow_c5_epoch=False)
        res["activity_uv_xray_imaging"][lbl] = r
        if r.get("n_rows", 0) > 0:
            print(f"  [ACT/IMG HIT] {lbl:26s}: {r['n_rows']} row(s) -> {r['tables'][0]['rows'][:2]}", flush=True)
        time.sleep(0.06)

    print("\n=== 6. Live AAVSO VSX API (300\", Epoch redacted) ===", flush=True)
    vsx_url = f"https://www.aavso.org/vsx/index.php?view=api.list&ra={ra16:.6f}&dec={dec16:.6f}&radius=0.08333&format=json"
    vr = http_get(vsx_url, timeout=25)
    if vr.get("ok"):
        try:
            vd = json.loads(vr["text"])
            vo = vd.get("VSXObjects", {}) if isinstance(vd, dict) else {}
            objs = vo.get("VSXObject", []) if isinstance(vo, dict) else []
            if isinstance(objs, dict):
                objs = [objs]
            clean_objs = [sanitize_vsx_obj(o) for o in objs[:25]]
            res["aavso_vsx_live_300arcsec"] = {"ok": True, "n_objects": len(objs), "epoch_redacted": True, "objects": clean_objs}
            print(f"  AAVSO VSX LIVE (300\"): {len(objs)} obj(s) -> {clean_objs[:3]}", flush=True)
        except Exception as e:
            res["aavso_vsx_live_300arcsec"] = {"ok": False, "error": str(e)}
    else:
        res["aavso_vsx_live_300arcsec"] = vr

    print("\n=== 7. Comparison Star EPIC 211732823 Static EPIC/Gaia Metadata ===", flush=True)
    comp_epic = vizier_query(
        "IV/34/epic",
        {"ID": "211732823", "-out": "ID,RAJ2000,DEJ2000,Kpmag,2MASS,UCAC,Teff,Rad,Mass,Dist,mType"},
        host=host,
    )
    comp_huber = vizier_query(
        "J/ApJS/224/2/table5",
        {"EPIC": "211732823", "-out": "EPIC,Teff,logg,Rad,Mass,Dist,Kpmag"},
        host=host,
    )
    comp_sep = None
    if comp_epic.get("ok") and comp_epic.get("tables"):
        r0 = comp_epic["tables"][0]["rows"][0]
        try:
            cra, cdec = float(r0["RAJ2000"]), float(r0["DEJ2000"])
            s_arc = angular_sep_arcsec(ra16, dec16, cra, cdec)
            comp_sep = {"sep_arcsec": round(s_arc, 2), "sep_deg": round(s_arc / 3600.0, 4), "ra2000": cra, "dec2000": cdec}
        except Exception:
            pass
    res["comparison_epic_211732823_static"] = {
        "EPIC_IV34": comp_epic,
        "Huber2016": comp_huber,
        "separation_from_211407372": comp_sep,
    }
    print(f"  EPIC 211732823 static: rows={comp_epic.get('n_rows')} sep={comp_sep}", flush=True)
    if comp_epic.get("tables"):
        print(f"    row0={comp_epic['tables'][0]['rows'][0]}", flush=True)

    out_path = "bib372/data/02_vizier_c5_gaia_var_audit.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
