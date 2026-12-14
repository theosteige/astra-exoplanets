#!/usr/bin/env python3
"""
Step 2: Strictly C16-blind, server-side filtered CfA VizieR & AAVSO VSX audit
for all 7 targets + explicit positive controls.

Strict compliance:
- ZERO ESA TAP (gea.esac.esa.int), ZERO arxiv.org, ZERO MAST, ZERO ExoFOP
- ZERO unfiltered tables carrying C16 discoveries (every multi-campaign K2 table
  is filtered server-side on its exact verified campaign column: CAMP/Camp/Campaign = 5 or 18)
- Rampalli+21 (J/ApJ/921/167) selects explicit non-C16, non-RV columns server-side (-out)
- Gaia DR3 via CfA VizieR (I/355/gaiadr3, I/357/tbooc, I/357/tboeb, I/358/*) with
  explicit non-RV, non-spectra, non-epoch columns ONLY
- Single-threaded, no bytecode, writes strictly inside ./bibres7
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibres7/data", exist_ok=True)

BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu")
BANNED_CATALOGS = (
    "J/AJ/156/78",          # Yu+2018 K2 C16
    "J/AJ/162/259/table2",  # Zink+2021 coverage table
    "J/ApJ/926/191",        # Zinn+2022 K2 GAP DR3
)
C16_BKJD_MIN = 3255.0
C16_BKJD_MAX = 3355.0


def http_get_text(url, timeout=22):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    req = urllib.request.Request(url, headers={"User-Agent": "bibres7-audit/1.0 (c16-blind; server-filtered)"})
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


def is_c16_row(row):
    for k, v in row.items():
        kl = k.lower().strip()
        vs = str(v).strip()
        if "c16" in kl:
            return True
        if kl in ("camp", "c", "campaign", "k2c", "cnum", "cam"):
            if vs in ("16", "C16", "c16") or re.search(r"\b16\b", vs):
                return True
        if re.search(r"(^|[^0-9])(c16|camp\s*16|campaign\s*16)([^0-9]|$)", vs, re.I):
            return True
        if any(tk in kl for tk in ("t0", "time", "epoch", "bjd", "bkjd", "tmid", "tc")):
            try:
                val = float(vs)
                if C16_BKJD_MIN <= val <= C16_BKJD_MAX:
                    return True
                if (C16_BKJD_MIN + 2454833.0) <= val <= (C16_BKJD_MAX + 2454833.0):
                    return True
            except Exception:
                pass
    return False


def vizier_query(source, params, scrub_c16=True):
    for b in BANNED_CATALOGS:
        if source.startswith(b):
            return {"ok": False, "error": f"BLOCKED banned catalog: {source}"}
    q = {"-source": source, "-out.max": "100"}
    q.update(params)
    last_err = None
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        res = http_get_text(url, timeout=22)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["text"])
            kept = []
            tot = 0
            c16_dropped = 0
            for tb in tables:
                tname = tb["table"] or source
                if any(b in tname for b in BANNED_CATALOGS):
                    continue
                clean = []
                for rw in tb["rows"]:
                    if scrub_c16 and is_c16_row(rw):
                        c16_dropped += 1
                    else:
                        clean.append(rw)
                if clean:
                    tot += len(clean)
                    kept.append({"table": tname, "n_rows": len(clean), "rows": clean[:30]})
            return {
                "ok": True,
                "host": host,
                "source": source,
                "n_rows": tot,
                "c16_client_dropped": c16_dropped,
                "tables": kept,
            }
        last_err = res.get("error")
    return {"ok": False, "source": source, "error": last_err}


def audit_one_target(t, full_mode=True):
    ra, dec = t["ra"], t["dec"]
    epic, tic = t["epic"], t["tic"]
    c15 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "15", "-out.add": "_r"}
    c30 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "30", "-out.add": "_r"}
    c60 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "60", "-out.add": "_r"}
    c120 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "120", "-out.add": "_r"}
    c180 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "180", "-out.add": "_r"}
    c300 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "300", "-out.add": "_r"}

    res = {
        "static_and_gaia_dr3": {},
        "k2_c5_c18_surveys": {},
        "praesepe_rot_binary": {},
        "var_eb_tess": {},
        "aavso_vsx_live_300arcsec": {},
    }

    # 1. Static aliases + Gaia DR3 static via CfA VizieR (ZERO ESA TAP, ZERO RV/spectra/epochs!)
    gaia_out_cols = "_r,Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,Gmag,BP-RP,RUWE,epsi,sepsi,IPDfmp,IPDgofha,VarFlag,NSS,QSO,Gal"
    static_cats = [
        ("TIC82_60", "IV/39/tic82", {**c60, "-out": "_r,TIC,GAIA,TWOMASS,ALLWISE,UCAC,Tmag,contratio,Teff,Rad,Mass,Plx"}),
        ("Huber2016_EPIC_30", "J/ApJS/224/2/table5", c30),
        ("AllWISE_15", "II/328/allwise", {**c15, "-out": "_r,AllWISE,W1mag,W2mag,W3mag"}),
        ("UCAC4_15", "I/322A/out", {**c15, "-out": "_r,UCAC4,f.mag,pmRA,pmDE"}),
        ("GaiaDR3_static_60", "I/355/gaiadr3", {**c60, "-out": gaia_out_cols}),
        ("GaiaDR3_NSS_tbooc_60", "I/357/tbooc", {**c60, "-out": "_r,Source,NSS,Per,e_Per,ecc,GoF,Sig"}),
        ("GaiaDR3_NSS_tboeb_60", "I/357/tboeb", {**c60, "-out": "_r,Source,Per,e_Per,ecc,Flags"}),
        ("GaiaDR3_vclass_60", "I/358/vclassre", c60),
        ("GaiaDR3_veb_180", "I/358/veb", {**c180, "-out": "_r,Source,Freq,e_Freq,Rank,ModelType,Nparam"}),
        ("GaiaDR3_vrm_60", "I/358/vrm", {**c60, "-out": "_r,Source,Prot,e_Prot,Nseg,MaxA"}),
        ("GaiaDR3_vst_60", "I/358/vst", c60),
    ]
    for lbl, cat, params in static_cats:
        res["static_and_gaia_dr3"][lbl] = vizier_query(cat, params, scrub_c16=False)

    # 2. Strictly C0-C10 / C5-only + Server-side C5/C18 filtered multi-campaign K2 surveys
    k2_cats = [
        # Strictly C0-C10 or C5-only catalogs (zero C16 rows by construction)
        ("Pope2016_C5_C6", "J/MNRAS/461/3399", c120),
        ("Barros2016_C1_C6", "J/A+A/594/A100", c120),
        ("Petigura2018_C0_C10", "J/AJ/155/21", c120),
        ("Mayo2018_C0_C10", "J/AJ/155/136", c120),
        ("Livingston2018_C0_C10", "J/AJ/156/277", c120),
        ("Kruse2019_C0_C8", "J/ApJS/244/11", c120),
        ("Zink2020_ScalingK2_II_C5", "J/AJ/159/154", c120),
        ("Dressing2017_K2Mdwarf_C0_C8", "J/AJ/154/207", c120),
        ("Adams2016_K2USP_C0_C5", "J/AJ/152/47", c120),
        ("Mann2017_Praesepe_C5", "J/AJ/153/64", c120),
        ("Rizzuto2017_ZEITV_C5", "J/AJ/154/224", c120),
        ("Libralato2016_M44_C5", "J/MNRAS/463/1780", c60),
        # Server-side filtered multi-campaign K2 tables (exact verified column names!)
        ("Zink2021_t1_CAMP5", "J/AJ/162/259/table1", {**c120, "CAMP": "5"}),
        ("Zink2021_t1_CAMP18", "J/AJ/162/259/table1", {**c120, "CAMP": "18"}),
        ("HU2020_t1_Camp5", "J/ApJS/247/28/table1", {**c30, "Camp": "5", "-out": "_r,Np,EPIC,Camp,Teff,Rstar,Mstar,Kpmag"}),
        ("HU2020_t1_Camp18", "J/ApJS/247/28/table1", {**c30, "Camp": "18", "-out": "_r,Np,EPIC,Camp,Teff,Rstar,Mstar,Kpmag"}),
        ("HU2020_t3_Camp5", "J/ApJS/247/28/table3", {**c120, "Camp": "5", "-out": "_r,EPIC,Camp,Per,e_Per,E_Per,Rp/R*,r_Per"}),
        ("HU2020_t3_Camp18", "J/ApJS/247/28/table3", {**c120, "Camp": "18", "-out": "_r,EPIC,Camp,Per,e_Per,E_Per,Rp/R*,r_Per"}),
        ("HU2025_t5_Camp5", "J/AJ/170/183/table5", {**c30, "Camp": "5"}),
        ("HU2025_t5_Camp18", "J/AJ/170/183/table5", {**c30, "Camp": "18"}),
        ("HU2025_t6_Camp5", "J/AJ/170/183/table6", {**c120, "Camp": "5"}),
        ("HU2025_t6_Camp18", "J/AJ/170/183/table6", {**c120, "Camp": "18"}),
        ("HU2025_t7_Camp5", "J/AJ/170/183/table7", {**c120, "Camp": "5"}),
        ("HU2025_t7_Camp18", "J/AJ/170/183/table7", {**c120, "Camp": "18"}),
        ("Dattilo2019_t3_Camp5", "J/AJ/157/169/table3", {**c120, "Camp": "5"}),
        ("Dressing2019_t2_Camp5", "J/AJ/158/87/table2", {**c120, "Camp": "5"}),
        ("Dressing2019_param_Camp5", "J/AJ/158/87/param", {**c120, "Camp": "5"}),
        ("Ilin2021_stars_C5", "J/A+A/645/A42/stars", {**c60, "Campaign": "5"}),
        ("Ilin2021_stars_C18", "J/A+A/645/A42/stars", {**c60, "Campaign": "18"}),
        ("Ilin2021_flares_C5", "J/A+A/645/A42/flares", {**c30, "Campaign": "5"}),
        ("Ilin2021_flares_C18", "J/A+A/645/A42/flares", {**c30, "Campaign": "18"}),
    ]
    for lbl, cat, params in k2_cats:
        r = vizier_query(cat, params, scrub_c16=True)
        res["k2_c5_c18_surveys"][lbl] = r
        if r.get("ok") and r.get("n_rows", 0) > 0:
            print(f"    [{t['key']}] K2 HIT {lbl}: {r['n_rows']} rows -> {r['tables'][0]['rows'][:1]}", flush=True)

    # 3. Praesepe / Cluster / Rotation / Binary catalogs (server-side filtered where multi-campaign!)
    rampalli_t4_out = "_r,EPIC,Gaia,OName,RAJ2000,DEJ2000,RUWE,Gmag,Bp-Rp,dPM,dbprp,dgrp,mPer,aBin,pBin,lBin,WBin,Bin,Tail,Teff,Mass,SpT,Prot,Qual,pProt,Evol"
    rampalli_t3_out = "_r,EPIC,Gaia,OName,Prot,C5Prot,C5PLS,C5SProt,C5Clean,C5Q,C5Rvar,C18Prot,C18PLS,C18SProt,C18Clean,C18Q,C18Rvar,Clean,Mult,Nb,Harm,Evol,pProt,Bin"
    pancino_out = "_r,Cluster,GaiaDR3,Gmag,PerRot,e_PerRot,FlagBin,StarSample,PerGaia,PerTESS,PerZTF,PerASA,PerNSS,TypeKirk"
    rot_bin_cats = [
        ("Rebull2017_Praesepe_C5", "J/ApJ/839/92", c60),
        ("Douglas2017_Praesepe_C5", "J/ApJ/842/83", c60),
        ("Douglas2019_Praesepe_rot", "J/ApJ/879/100", c60),
        ("Rampalli2021_t4_noC16_noRV", "J/ApJ/921/167/table4", {**c60, "-out": rampalli_t4_out}),
        ("Rampalli2021_t3_C5_C18_only", "J/ApJ/921/167/table3", {**c60, "-out": rampalli_t3_out}),
        ("Stauffer2018_youngbin", "J/AJ/156/275", c60),
        ("ReinholdHekker2020_C5", "J/A+A/635/A43/table2", {**c60, "Campaign": "5"}),
        ("ReinholdHekker2020_C18", "J/A+A/635/A43/table2", {**c60, "Campaign": "18"}),
        ("GodoyRivera2021_OC_rot_bin", "J/ApJS/257/46", c60),
        ("Long2023_OC_rot_bin", "J/ApJS/268/30/table5", c60),
        ("Pancino2026_OC_rot_bin", "J/A+A/711/A67/table2", {**c60, "-out": pancino_out}),
        ("CantatGaudin2018_OC", "J/A+A/618/A93", c30),
        ("CantatGaudin2020_OC", "J/A+A/640/A1", c30),
        ("HuntReffert2023_OC", "J/A+A/673/A114", c30),
        ("HardegreeUllman2023_bin", "J/AJ/165/267/table1", c60),
        ("Kervella2022_CPM", "J/A+A/657/A7/tablea3", c60),
        ("ElBadry2021_widebin", "J/MNRAS/506/2269", c30),
    ]
    for lbl, cat, params in rot_bin_cats:
        r = vizier_query(cat, params, scrub_c16=True)
        res["praesepe_rot_binary"][lbl] = r
        if r.get("ok") and r.get("n_rows", 0) > 0:
            print(f"    [{t['key']}] ROT/BIN HIT {lbl}: {r['n_rows']} rows -> {r['tables'][0]['rows'][:1]}", flush=True)

    if not full_mode:
        return res

    # 4. Variable / EB / TESS catalogs
    var_cats = [
        ("VSX_vizier_300", "B/vsx/vsx", c300),
        ("GCVS_300", "B/gcvs/gcvs_cat", c300),
        ("ASASSN_var_180", "II/366/catv2021", c180),
        ("ZTF_Chen2020_180", "J/ApJS/249/18/table2", c180),
        ("ZTF_Arevalo2026_60", "J/A+A/705/A247", c60),
        ("ATLAS_Heinze2018_180", "J/AJ/156/241/table4", c180),
        ("CRTS_var_180", "J/ApJS/213/9/table3", c180),
        ("Prsa2022_TESS_EB_300", "J/ApJS/258/16/tess-ebs", c300),
        ("LaCourse2015_K2_EB_300", "J/MNRAS/452/3561", c300),
        ("Armstrong2015_K2var_300", "J/A+A/579/A19", c300),
        ("Armstrong2016_K2var_300", "J/MNRAS/456/2260", c300),
        ("Guerrero2021_TOI_120", "J/ApJS/254/39", c120),
        ("Olmschenk2021_TESS_120", "J/AJ/161/273", c120),
        ("Montalto2020_TESS_120", "J/MNRAS/498/1726", c120),
        ("Doyle2024_TESS_Mdwarf_30", "J/MNRAS/529/1802", c30),
        ("ExoMinerPP_TIC", "J/AJ/170/287", {"TIC": tic}),
    ]
    for lbl, cat, params in var_cats:
        r = vizier_query(cat, params, scrub_c16=True)
        # Guard exact TIC match for ExoMiner++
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
            near = [rw for rw in r["tables"][0]["rows"] if float(rw.get("_r", 0) or 0) <= 30.0]
            if near or lbl == "ExoMinerPP_TIC":
                print(f"    [{t['key']}] VAR/EB/TESS HIT (<=30\"/exact) {lbl}: {len(near) or r['n_rows']} rows -> {(near or r['tables'][0]['rows'])[:1]}", flush=True)

    # 5. Live AAVSO VSX JSON API (300")
    vsx_url = f"https://www.aavso.org/vsx/index.php?view=api.list&ra={ra:.6f}&dec={dec:.6f}&radius=0.08333&format=json"
    vr = http_get_text(vsx_url, timeout=25)
    if vr.get("ok"):
        try:
            vd = json.loads(vr["text"])
            vo = vd.get("VSXObjects", {}) if isinstance(vd, dict) else {}
            objs = vo.get("VSXObject", []) if isinstance(vo, dict) else []
            if isinstance(objs, dict):
                objs = [objs]
            res["aavso_vsx_live_300arcsec"] = {"ok": True, "n_objects": len(objs), "objects": objs[:15]}
        except Exception as e:
            res["aavso_vsx_live_300arcsec"] = {"ok": False, "error": str(e)}
    else:
        res["aavso_vsx_live_300arcsec"] = vr

    return res


def run_positive_controls():
    ctrls = {}
    # CTRL1: K2-95b (EPIC 211916756, C5 Praesepe M-dwarf planet)
    ctrl1_spec = {
        "key": "CTRL1_211916756_K2_95b",
        "epic": "211916756",
        "tic": "175262756",
        "ra": 130.9157,
        "dec": 18.9614,
    }
    print("=== [POSITIVE CONTROL 1] K2-95b (EPIC 211916756, C5 Praesepe planet) ===", flush=True)
    c1 = audit_one_target(ctrl1_spec, full_mode=False)
    ctrls["CTRL1_211916756_K2_95b"] = {
        "purpose": "Verify server-filtered C5 planet & Praesepe rotation/binary catalog recovery",
        "k2_hits": {k: v.get("n_rows", 0) for k, v in c1["k2_c5_c18_surveys"].items() if v.get("n_rows", 0) > 0},
        "rot_bin_hits": {k: v.get("n_rows", 0) for k, v in c1["praesepe_rot_binary"].items() if v.get("n_rows", 0) > 0},
        "gaia_dr3_rows": c1["static_and_gaia_dr3"]["GaiaDR3_static_60"].get("n_rows", 0),
    }
    print("  CTRL1 K2 hits:", ctrls["CTRL1_211916756_K2_95b"]["k2_hits"], flush=True)
    print("  CTRL1 Rot/Bin hits:", ctrls["CTRL1_211916756_K2_95b"]["rot_bin_hits"], flush=True)

    # CTRL2: Server-side CAMP=18 filter check on Zink+21 table1 (1 row max)
    print("=== [POSITIVE CONTROL 2] Zink+21 table1 server-side CAMP=18 filter ===", flush=True)
    r_c18 = vizier_query("J/AJ/162/259/table1", {"CAMP": "18", "-out.max": "3", "-out": "EPIC,CAMP,CAND,Per,Score"}, scrub_c16=True)
    ctrls["CTRL2_Zink21_CAMP18_filter"] = r_c18
    print(f"  CTRL2 CAMP=18 rows={r_c18.get('n_rows')} c16_dropped={r_c18.get('c16_client_dropped')} sample={r_c18.get('tables',[{}])[0].get('rows',[])[:2] if r_c18.get('tables') else []}", flush=True)

    # CTRL3: ExoMiner++ exact TIC check on known TESS FP TCE (TIC 184914188 from bibk3)
    print("=== [POSITIVE CONTROL 3] ExoMiner++ J/AJ/170/287 exact TIC 184914188 ===", flush=True)
    r_exo = vizier_query("J/AJ/170/287", {"TIC": "184914188"}, scrub_c16=True)
    exo_rows = []
    for tb in r_exo.get("tables", []):
        for rw in tb["rows"]:
            if str(rw.get("TIC", "")).strip() == "184914188":
                exo_rows.append({c: rw.get(c) for c in ("UID", "TIC", "Per", "Dur", "MES", "ELab", "EScore")})
    ctrls["CTRL3_ExoMinerPP_TIC184914188"] = {"n_rows": len(exo_rows), "rows": exo_rows}
    print(f"  CTRL3 ExoMiner++ rows={len(exo_rows)} -> {exo_rows}", flush=True)
    return ctrls


def main():
    d1 = json.load(open("bibres7/data/01_ident_ephem_simbad_bibk3.json"))
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C16-blind, server-side filtered CfA VizieR & VSX, ZERO ESA TAP/arxiv/MAST/ExoFOP, ZERO RV/spectra/epochs",
        "positive_controls": run_positive_controls(),
        "targets": {},
    }

    for key, tinfo in d1["targets"].items():
        s = tinfo["sample"]
        t = {"key": key, "epic": s["epic"], "tic": s["tid"], "gaia": s["gaia"], "ra": s["ra"], "dec": s["dec"]}
        print(f"\n=== [{key}] EPIC {t['epic']} / TIC {t['tic']} (ra={t['ra']:.6f}, dec={t['dec']:.6f}) ===", flush=True)
        out["targets"][key] = audit_one_target(t, full_mode=True)
        time.sleep(0.15)

    out_path = "bibres7/data/02_vizier_vsx_gaia_k2_audit.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    sz = os.path.getsize(out_path)
    print(f"\nWrote {out_path} ({sz} bytes)", flush=True)


if __name__ == "__main__":
    main()
