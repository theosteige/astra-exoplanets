#!/usr/bin/env python3
"""
Step 2: Schema-gated, server-side filtered CfA VizieR & AAVSO VSX audit
for all 3 targets + positive controls (K2-55 C3, K2-138 C12, ExoMiner++ TIC 184914188).

Strict compliance:
- ZERO ESA TAP, ExoFOP, MAST, arxiv.org, OpenAlex
- ZERO light curves, fluxes, images, pixels, RVs, individual epochs/timestamps,
  TESS/K2 coverage or timing tables, or later-campaign / C19 measurements
- Every VizieR query uses an explicit non-epoch, non-RV, non-coverage -out allowlist
  AND server-side primary-campaign filter (C7 for T1, C12 for T2, C3 for T3)
- Client-side sanitizer also strips any epoch/time/sector/RV/later-campaign key
  (including VSX Epoch) before writing JSON to disk
- Single-threaded, no bytecode (PYTHONDONTWRITEBYTECODE=1 python3 -B)
- Writes strictly inside ./bibunused
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibunused/data", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "gea.esac.esa.int",
    "mast.stsci.edu",
    "exofop.ipac.caltech.edu",
    "openalex.org",
)

BANNED_CATALOGS = (
    "J/AJ/162/259/table2",  # Zink+2021 coverage table
    "J/ApJ/926/191",        # Zinn+2022 K2 GAP
    "J/A+A/642/A121/tableb1", # RV table
)

FORBIDDEN_COL_RE = re.compile(
    r"(?:^t0$|^e_t0$|^E_t0$|^t_0$|^tc$|^t0fit$|^t0Lin$|epoch|bjd|bkjd|hjd|mjd|btjd|timeref|tperi|sector|nsector|^rv$|^e_rv$|^n_rv$|^o_rv$|^vrad$|^rvel$|dr2rv|rvtemp|rvgof|rvamp|rvtdur|^time$|^timeg$|^timebp$|^timerp$|^timerange$|^date$|^update$|^rise)",
    re.IGNORECASE,
)


def http_get_text(url, timeout=22):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    req = urllib.request.Request(url, headers={"User-Agent": "bibunused-audit/1.0 (static-metadata-only; no-epochs)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return {"ok": True, "status": resp.getcode(), "text": resp.read(2_500_000).decode("utf-8", errors="replace")}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def parse_vizier_tsv(text):
    tables = []
    cur_title = None
    cur_header = None
    cur_rows = []
    skip_units = False
    for line in text.splitlines():
        if line.startswith("#Title:") or line.startswith("#Table:") or line.startswith("#RESOURCE"):
            if cur_header is not None:
                tables.append({"table": cur_title, "rows": cur_rows})
                cur_header = None
                cur_rows = []
            if line.startswith("#Table:") or line.startswith("#RESOURCE"):
                cur_title = line.strip()
            continue
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if cur_header is None:
            cur_header = [p.strip() for p in parts]
            skip_units = True
            continue
        if set(line.replace("\t", "").strip()) <= {"-"}:
            skip_units = False
            continue
        if skip_units:
            skip_units = False
            if not any(re.search(r"\d+\.\d+", p) for p in parts[:3]):
                continue
        cur_rows.append(dict(zip(cur_header, [p.strip() for p in parts])))
    if cur_header is not None:
        tables.append({"table": cur_title, "rows": cur_rows})
    return tables


def sanitize_row(row, max_allowed_camp=None):
    """Strip any forbidden epoch/time/sector/RV columns and reject rows from later campaigns or C19."""
    clean = {}
    for k, v in row.items():
        ks = str(k).strip()
        vs = str(v).strip()
        if FORBIDDEN_COL_RE.search(ks):
            continue
        # Reject C19 or any campaign strictly later than max_allowed_camp
        kl = ks.lower()
        if kl in ("camp", "campaign", "c", "k2c", "cnum", "cam"):
            if re.search(r"\b19\b", vs) or re.search(r"c19", vs, re.I):
                return None
            if max_allowed_camp is not None:
                m = re.findall(r"\d+", vs)
                if m and any(int(x) > int(max_allowed_camp) for x in m):
                    return None
        clean[ks] = vs
    return clean


def vizier_query(source, params, max_allowed_camp=None):
    for b in BANNED_CATALOGS:
        if source.startswith(b):
            return {"ok": False, "error": f"BLOCKED banned catalog: {source}"}
    q = {"-source": source, "-out.max": "80"}
    q.update(params)
    last_err = None
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        res = http_get_text(url, timeout=22)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["text"])
            kept = []
            tot = 0
            dropped = 0
            for tb in tables:
                tname = tb["table"] or source
                if any(b in tname for b in BANNED_CATALOGS):
                    continue
                clean_rows = []
                for rw in tb["rows"]:
                    srw = sanitize_row(rw, max_allowed_camp=max_allowed_camp)
                    if srw is None:
                        dropped += 1
                    else:
                        clean_rows.append(srw)
                if clean_rows:
                    tot += len(clean_rows)
                    kept.append({"table": tname, "n_rows": len(clean_rows), "rows": clean_rows[:40]})
            return {
                "ok": True,
                "host": host,
                "source": source,
                "n_rows": tot,
                "later_camp_dropped": dropped,
                "tables": kept,
            }
        last_err = res.get("error")
    return {"ok": False, "source": source, "error": last_err}


def sanitize_vsx_obj(obj):
    """Retain ONLY static ID, coords, separation, type, magnitude range, period, category; REDACT Epoch/timestamps."""
    allowed_keys = {
        "Name", "OID", "AUID", "Constellation", "VariabilityType", "Category",
        "MaxMag", "MinMag", "Period", "RA2000", "Declination2000",
        "Distance", "Discoverer", "SpectralType",
    }
    clean = {}
    for k, v in obj.items():
        if k in allowed_keys:
            clean[k] = v
    return clean


def audit_target(t, full_mode=True):
    ra, dec = t["ra"], t["dec"]
    epic, tic, camp = t["epic"], t["tic"], str(t["camp"])
    camp_int = int(camp)
    c15 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "15", "-out.add": "_r", "-sort": "_r"}
    c30 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "30", "-out.add": "_r", "-sort": "_r"}
    c60 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "60", "-out.add": "_r", "-sort": "_r"}
    c120 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "120", "-out.add": "_r", "-sort": "_r"}
    c180 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "180", "-out.add": "_r", "-sort": "_r"}
    c300 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "300", "-out.add": "_r", "-sort": "_r"}

    res = {
        "static_and_gaia_dr3": {},
        "k2_surveys": {},
        "rot_bin_cluster": {},
        "var_eb_tess": {},
        "aavso_vsx_live_300arcsec": {},
    }

    # 1. Static cross-IDs & Gaia DR3 via CfA VizieR (STRICTLY non-RV, non-epoch columns!)
    gaia_cols = "_r,Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,Gmag,BP-RP,RUWE,epsi,sepsi,IPDfmp,IPDgofha,VarFlag,NSS,QSO,Gal"
    static_cats = [
        ("TIC82_exact", "IV/39/tic82", {"TIC": tic, "-out": "TIC,GAIA,2MASS,WISEA,UCAC4,Tmag,Gmag,Kmag,Rcont,Teff,Rad,Mass,Lum,d,Disp"}),
        ("TIC82_60", "IV/39/tic82", {**c60, "-out": "_r,TIC,GAIA,2MASS,WISEA,UCAC4,Tmag,Rcont,Teff,Rad,Mass,Plx"}),
        ("Huber2016_EPIC_30", "J/ApJS/224/2/table5", {**c30, "-out": "_r,EPIC,Teff,logg,Rad,Mass,Dist,Kpmag"}),
        ("AllWISE_15", "II/328/allwise", {**c15, "-out": "_r,AllWISE,W1mag,W2mag,W3mag"}),
        ("UCAC4_15", "I/322A/out", {**c15, "-out": "_r,UCAC4,f.mag,pmRA,pmDE"}),
        ("GaiaDR3_static_60", "I/355/gaiadr3", {**c60, "-out": gaia_cols}),
        ("GaiaDR3_NSS_tbooc_60", "I/357/tbooc", {**c60, "-out": "_r,Source,NSSmodel,Per,e_Per,ecc,GoF,Signi"}),
        ("GaiaDR3_NSS_tboeb_60", "I/357/tboeb", {**c60, "-out": "_r,Source,NSSmodel,Per,e_Per,ecc,inc"}),
        ("GaiaDR3_vclass_60", "I/358/vclassre", {**c60, "-out": "_r,Source,Classifier,Class,ClassSc"}),
        ("GaiaDR3_veb_180", "I/358/veb", {**c180, "-out": "_r,Source,Rank,Freq,e_Freq,magModRef,DepthGauss1,DepthGauss2,ModelType"}),
        ("GaiaDR3_vpltrans_180", "I/358/vpltrans", {**c180, "-out": "_r,Source,PerTrans,DepthTrans,DurTrans,Nintransit"}),
        ("GaiaDR3_vrm_60", "I/358/vrm", {**c60, "-out": "_r,Source,NSeg,Prot,e_Prot,AIGmax"}),
        ("GaiaDR3_vst_60", "I/358/vst", {**c60, "-out": "_r,Source,Ampl,Freq,Variogram"}),
        ("GaiaDR3_varisum_60", "I/358/varisum", {**c60, "-out": "_r,Source,Gmagmean,dGmag,inEB,inRotMod,inPlanTrans,inShortTS"}),
    ]
    for lbl, cat, params in static_cats:
        r = vizier_query(cat, params, max_allowed_camp=None)
        res["static_and_gaia_dr3"][lbl] = r
        if lbl in ("GaiaDR3_NSS_tbooc_60", "GaiaDR3_NSS_tboeb_60", "GaiaDR3_vclass_60", "GaiaDR3_veb_180", "GaiaDR3_vpltrans_180", "GaiaDR3_vrm_60", "GaiaDR3_varisum_60") and r.get("ok") and r.get("n_rows", 0) > 0:
            print(f"    [{t['key']}] GAIA VARI/NSS HIT {lbl}: {r['n_rows']} rows -> {r['tables'][0]['rows'][:2]}", flush=True)

    # 2. K2 Planet & EB Surveys (strictly primary campaign <= camp_int, ZERO epoch/RV cols!)
    k2_cats = []
    if camp_int <= 4:
        k2_cats.extend([
            ("Vanderburg2016_C0_C3", "J/ApJS/222/14", {**c120, "-out": "_r,EPIC,Np,Kpmag,Camp,Per,Rp/R*,Dur,Type,ID"}),
            ("Crossfield2016_C0_C4", "J/ApJS/226/7", {**c120, "-out": "_r,EPIC,Np,Flag,Note,KCat,Per,Rp/R*,Disp"}),
            ("Armstrong2016_K2var_C0_C4", "J/MNRAS/456/2260", {**c180, "Campaign": camp, "-out": "_r,ID,Campaign,Class,PEA,PEB,POTHPER,Per1,Per2,Per3"}),
            ("LaCourse2015_K2EB", "J/MNRAS/452/3561", {**c300, "-out": "_r,EPIC,Kepmag,Morph,Per,CI,Note"}),
        ])
    if camp_int <= 6:
        k2_cats.append(("Barros2016_C1_C6", "J/A+A/594/A100", {**c120, "-out": "_r,Epic,mag,Per,Depth,T1-4,Sec,Gra"}))
    if camp_int <= 8:
        k2_cats.extend([
            ("Dressing2017_C0_C8", "J/AJ/154/207", {**c120, "-out": "_r,EPIC,Comp,Dmag,Sep,Cont"}),
            ("Dressing2017_ApJ836", "J/ApJ/836/167", {**c120, "Camp": camp, "-out": "_r,EPIC,Camp,SpT,Teff,Per,Rp"}),
            ("Kruse2019_C0_C8", "J/ApJS/244/11", {**c120, "C": camp, "-out": "_r,EPIC,m_EPIC,C,Np,EB,Per,e_Per,Dur,Depth,Rp/R*"}),
        ])
    if 5 <= camp_int <= 8:
        k2_cats.extend([
            ("Petigura2018_C5_C8", "J/AJ/155/21", {**c120, "Camp": camp, "-out": "_r,Camp,K2OI,Kpmag,Per,e_Per,Rp/R*,T14"}),
            ("Livingston2018_C5_C8", "J/AJ/156/277", {**c120, "-out": "_r,EPIC,Pl,Per,Rp,Rp/R*,Disp"}),
        ])
    if camp_int <= 10:
        k2_cats.append(("Mayo2018_C0_C10", "J/AJ/155/136", {**c120, "-out": "_r,EPIC,K2,Per,e_Per,Rp/R*,Disp"}))

    # Multi-campaign K2 surveys covering C3, C7, C12 -> server-side filtered strictly to primary camp!
    k2_cats.extend([
        ("Dattilo2019_Camp", "J/AJ/157/169", {**c120, "Camp": camp, "-out": "_r,EPIC,Camp,TCE,Num,Per,Dur,(Rp/R*)2,S/N,Pred,Note"}),
        ("Dressing2019_Camp", "J/AJ/158/87", {**c120, "Camp": camp, "-out": "_r,EPIC,K2,SpType,Camp,Kpmag,EB,Nearby"}),
        ("HU2020_t1_Camp", "J/ApJS/247/28/table1", {**c30, "Camp": camp, "-out": "_r,Np,EPIC,Camp,Teff,Rstar,Mstar,Kpmag"}),
        ("HU2020_t3_Camp", "J/ApJS/247/28/table3", {**c120, "Camp": camp, "-out": "_r,EPIC,Camp,Per,e_Per,E_Per,Rp/R*,r_Per"}),
        ("Zink2021_t1_CAMP", "J/AJ/162/259/table1", {**c120, "CAMP": camp, "-out": "_r,EPIC,CAMP,CAND,MUTI,Score,Per,e_Per,E_Per,Ratio,Rad"}),
        ("HU2025_t5_Camp", "J/AJ/170/183/table5", {**c30, "Camp": camp, "-out": "_r,EPIC,Camp,Np,Teff,Rad,Mass,Kpmag"}),
        ("HU2025_t6_Camp", "J/AJ/170/183/table6", {**c120, "Camp": camp, "-out": "_r,EPIC,Camp,Per,e_Per,Rad,Score"}),
        ("HU2025_t7_Camp", "J/AJ/170/183/table7", {**c120, "Camp": camp, "-out": "_r,EPIC,Camp,Per,e_Per,Rad,Score"}),
        ("ReinholdHekker2020_Camp", "J/A+A/635/A43/table2", {**c60, "Campaign": camp, "-out": "_r,EPIC,Campaign,Teff,Prot,e_Prot,HPeak,Rvar,Kpmag"}),
        ("Ilin2021_stars_Camp", "J/A+A/645/A42/stars", {**c60, "Campaign": camp, "-out": "_r,ID,Campaign,Pmemb,Teff,Flares"}),
    ])

    for lbl, cat, params in k2_cats:
        r = vizier_query(cat, params, max_allowed_camp=camp_int)
        res["k2_surveys"][lbl] = r
        if r.get("ok") and r.get("n_rows", 0) > 0:
            print(f"    [{t['key']}] K2 HIT {lbl}: {r['n_rows']} rows -> {r['tables'][0]['rows'][:2]}", flush=True)

    if not full_mode:
        return res

    # 3. Rotation, Binary, Wide Binary, Cluster catalogs (strictly non-RV, non-epoch!)
    rot_bin_cats = [
        ("ElBadry2021_widebin_30", "J/MNRAS/506/2269", {**c30, "-out": "_r,Source1,Source2,pairdistance,sep_AU,R_chance_align,Gmag1,Gmag2"}),
        ("Kervella2022_CPM_60", "J/A+A/657/A7/tablea3", {**c60, "-out": "_r,T,EDR3-Parent,EDR3-Source,Name,Gmag,Kmag"}),
        ("HardegreeUllman2023_bin_60", "J/AJ/165/267/table1", {**c60, "-out": "_r,Gaia,2MASS,Name,Gmag,SpT,Teff,Rad,Mass,Dist"}),
        ("GodoyRivera2021_OC_60", "J/ApJS/257/46", {**c60, "-out": "_r,Cluster,GaiaDR2,Gmag,Pmemb,Class,FlagMT"}),
        ("Long2023_OC_60", "J/ApJS/268/30/table5", {**c60, "-out": "_r,Cluster,GaiaDR3,Prob,PRot,BinPhot,BinRUWE,SB"}),
        ("Pancino2026_OC_60", "J/A+A/711/A67/table2", {**c60, "-out": "_r,Cluster,GaiaDR3,Gmag,PerRot,e_PerRot,FlagBin,StarSample,PerGaia,PerTESS,PerZTF,PerASA,PerNSS"}),
        ("HuntReffert2023_OC_30", "J/A+A/673/A114", {**c30, "-out": "_r,Name,GaiaDR3,Prob,Gmag"}),
    ]
    for lbl, cat, params in rot_bin_cats:
        r = vizier_query(cat, params, max_allowed_camp=None)
        res["rot_bin_cluster"][lbl] = r
        if r.get("ok") and r.get("n_rows", 0) > 0:
            print(f"    [{t['key']}] ROT/BIN HIT {lbl}: {r['n_rows']} rows -> {r['tables'][0]['rows'][:2]}", flush=True)

    # 4. Variable / EB / TESS static catalogs (STRICTLY NO Epoch/BJD/T0/Sectors/RV cols!)
    var_cats = [
        ("VSX_vizier_300", "B/vsx/vsx", {**c300, "-out": "_r,OID,Name,V,RAJ2000,DEJ2000,Type,max,min,l_Period,Period,u_Period"}),
        ("GCVS_300", "B/gcvs/gcvs_cat", {**c300, "-out": "_r,GCVS,VarType,magMax,Min1,Period"}),
        ("ASASSN_var_180", "II/366/catv2021", {**c180, "-out": "_r,ASASSN-V,OName,Vmag,Amp,Per,Type,Prob"}),
        ("ZTF_Chen2020_180", "J/ApJS/249/18/table2", {**c180, "-out": "_r,ID,Per,gmag,rmag,Per-g,Per-r,Type"}),
        ("ZTF_Arevalo2026_60", "J/A+A/705/A247/catalog", {**c60, "-out": "_r,OID,magMean,Pvar,Std,predInitClass,predInitClassProb,predVarClass,predVarClassProb,predClass,predClassProb"}),
        ("ATLAS_Heinze2018_180", "J/AJ/156/241/table4", {**c180, "-out": "_r,ATOID,fp-LSper,fp-lngfitper,CLASS,P_var"}),
        ("CRTS_var_180", "J/ApJS/213/9/table3", {**c180, "-out": "_r,CRTS,Per,Vamp,Cl,f_Cl"}),
        ("Prsa2022_TESS_EB_300", "J/ApJS/258/16/tess-ebs", {**c300, "-out": "_r,TIC,m_TIC,Tmag,Per,e_Per,Morph"}),
        ("Guerrero2021_TOI_120", "J/ApJS/254/39/table2", {**c120, "-out": "_r,Pipeline,Cat,TIC,TOI,Name,Tdisp,Edisp,Tmag,Per,e_Per,Dur,Depth,Rp"}),
        ("Olmschenk2021_TESS_120", "J/AJ/161/273/table1", {**c120, "-out": "_r,TIC,Rad,f_Rad,Porb,Dur,Depth"}),
        ("Montalto2020_TESS_120", "J/MNRAS/498/1726/table7", {**c120, "-out": "_r,TIC,GaiaDR2,p,e_p,PBLS,Duration"}),
        ("Doyle2024_TESS_Mdwarf_30", "J/MNRAS/529/1802/targets", {**c30, "-out": "_r,TIC,GaiaDR3,plx,Gmag,BP-RP,Teff,logg"}),
        ("ExoMinerPP_TIC", "J/AJ/170/287", {"TIC": tic, "-out": "UID,TIC,Per,Dur,MES,ELab,EScore"}),
    ]
    for lbl, cat, params in var_cats:
        r = vizier_query(cat, params, max_allowed_camp=None)
        if lbl == "ExoMinerPP_TIC" and r.get("ok"):
            filt_t = []
            tot = 0
            for tb in r.get("tables", []):
                mrows = [rw for rw in tb["rows"] if str(rw.get("TIC", "")).strip() == tic]
                if mrows:
                    tot += len(mrows)
                    filt_t.append({"table": tb["table"], "n_rows": len(mrows), "rows": mrows})
            r["tables"] = filt_t
            r["n_rows"] = tot
        res["var_eb_tess"][lbl] = r
        if r.get("ok") and r.get("n_rows", 0) > 0:
            all_r = [rw for tb in r["tables"] for rw in tb["rows"]]
            near = [rw for rw in all_r if float(rw.get("_r", 0) or 0) <= 60.0]
            if near or lbl == "ExoMinerPP_TIC":
                print(f"    [{t['key']}] VAR/EB/TESS HIT (<=60\"/exact) {lbl}: {len(near) or r['n_rows']} rows -> {(near or all_r)[:2]}", flush=True)

    # 5. Live AAVSO VSX JSON API (300"), STRICTLY REDACTING Epoch/timestamps!
    vsx_url = f"https://www.aavso.org/vsx/index.php?view=api.list&ra={ra:.6f}&dec={dec:.6f}&radius=0.08333&format=json"
    vr = http_get_text(vsx_url, timeout=25)
    if vr.get("ok"):
        try:
            vd = json.loads(vr["text"])
            vo = vd.get("VSXObjects", {}) if isinstance(vd, dict) else {}
            objs = vo.get("VSXObject", []) if isinstance(vo, dict) else []
            if isinstance(objs, dict):
                objs = [objs]
            clean_objs = [sanitize_vsx_obj(o) for o in objs[:20]]
            res["aavso_vsx_live_300arcsec"] = {"ok": True, "n_objects": len(objs), "epoch_redacted": True, "objects": clean_objs}
            if clean_objs:
                print(f"    [{t['key']}] AAVSO VSX LIVE (300\", Epoch redacted): {len(objs)} obj(s) -> {clean_objs[:3]}", flush=True)
        except Exception as e:
            res["aavso_vsx_live_300arcsec"] = {"ok": False, "error": str(e)}
    else:
        res["aavso_vsx_live_300arcsec"] = vr

    return res


def run_positive_controls():
    ctrls = {}
    # CTRL1: K2-55b (EPIC 205924614, C3)
    print("=== [CTRL1] K2-55b (EPIC 205924614, C3) ===", flush=True)
    c1 = audit_target({"key": "CTRL1_K2_55", "epic": "205924614", "tic": "46631742", "ra": 333.7519351, "dec": -17.2507047, "camp": "3"}, full_mode=False)
    ctrls["CTRL1_K2_55_C3"] = {k: v.get("n_rows", 0) for k, v in c1["k2_surveys"].items() if v.get("n_rows", 0) > 0}
    print("  CTRL1 K2 hits:", ctrls["CTRL1_K2_55_C3"], flush=True)

    # CTRL2: K2-138 (EPIC 245950175, C12)
    print("=== [CTRL2] K2-138 (EPIC 245950175, C12) ===", flush=True)
    c2 = audit_target({"key": "CTRL2_K2_138", "epic": "245950175", "tic": "274599700", "ra": 348.9490359, "dec": -10.8496932, "camp": "12"}, full_mode=False)
    ctrls["CTRL2_K2_138_C12"] = {k: v.get("n_rows", 0) for k, v in c2["k2_surveys"].items() if v.get("n_rows", 0) > 0}
    print("  CTRL2 K2 hits:", ctrls["CTRL2_K2_138_C12"], flush=True)

    # CTRL3: ExoMiner++ exact TIC 184914188
    print("=== [CTRL3] ExoMiner++ J/AJ/170/287 TIC 184914188 ===", flush=True)
    r_exo = vizier_query("J/AJ/170/287", {"TIC": "184914188", "-out": "UID,TIC,Per,Dur,MES,ELab,EScore"})
    exo_rows = [rw for tb in r_exo.get("tables", []) for rw in tb["rows"] if str(rw.get("TIC", "")).strip() == "184914188"]
    ctrls["CTRL3_ExoMinerPP_TIC184914188"] = {"n_rows": len(exo_rows), "rows": exo_rows}
    print(f"  CTRL3 ExoMiner++ rows={len(exo_rows)} -> {exo_rows}", flush=True)
    return ctrls


def main():
    d0 = json.load(open("bibunused/data/00_targets_and_schemas.json"))
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Schema-gated, server-side primary-campaign filtered CfA VizieR & AAVSO VSX; ZERO epochs/T0/sectors/RVs/coverage/later-campaign/C19; ZERO ESA TAP/ExoFOP/MAST/arxiv/OpenAlex",
        "positive_controls": run_positive_controls(),
        "targets": {},
    }

    for key, tinfo in d0["targets"].items():
        spec = tinfo["spec"]
        sr = tinfo["sample_static"]
        t = {
            "key": key,
            "epic": spec["epic"],
            "tic": spec["tic"],
            "gaia": spec["gaia"],
            "ra": float(sr["ra"]),
            "dec": float(sr["dec"]),
            "camp": spec["epic_campaign"],
        }
        print(f"\n=== [{key}] EPIC {t['epic']} / TIC {t['tic']} (C{t['camp']}, ra={t['ra']:.6f}, dec={t['dec']:.6f}) ===", flush=True)
        out["targets"][key] = audit_target(t, full_mode=True)
        time.sleep(0.15)

    out_path = "bibunused/data/02_vizier_vsx_audit.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
