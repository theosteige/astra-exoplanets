#!/usr/bin/env python3
"""
Step 3: AAVSO VSX live API (300"), VizieR static variable/EB/Gaia-DR3-vari/non-RV-NSS,
C5/C6 rotation (strictly server-side filtered for multi-campaign), open cluster membership,
and multiplicity / binarity / high-res imaging catalogs for all 7 targets + 60" Gaia DR3 neighbors.

Strict compliance:
- Single-threaded, PYTHONDONTWRITEBYTECODE=1, python3 -B.
- ZERO arxiv.org, MAST, ExoFOP, or ESA Gaia TAP calls.
- ZERO RV, spectra, epoch photometry, flux, or images/pixels.
- Strictly C5/C6-only holdout integrity: ZERO C16/17/18 coverage, times, or reports;
  multi-campaign rotation/flare catalogs filtered server-side by Campaign=5/6 (else skipped);
  TESS EB query omits BJD0/timing columns server-side.
"""
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk7/data", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "mast.stsci.edu",
    "exofop.ipac.caltech.edu",
    "gea.esac.esa.int",
)

RESERVED_CAMP_RE = re.compile(r"(^|[^0-9])(c?16|c?17|c?18|camp\s*1[678]|campaign\s*1[678])([^0-9]|$)", re.I)


def http_fetch(url, timeout=24):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "bibk7-c5c6-prior-art-audit/1.0 (metadata-only; holdout-blind)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return {"ok": True, "status": resp.getcode(), "text": resp.read(2_500_000).decode("utf-8", errors="replace")}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "error": e.read(300).decode("utf-8", errors="replace")}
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


def is_reserved_row(row, allowed_camp):
    for k, v in row.items():
        kl = k.lower().strip()
        vs = str(v).strip()
        if kl in ("camp", "campaign", "k2c", "cnum", "cam"):
            nums = re.findall(r"\d+", vs)
            if any(int(n) in (16, 17, 18) for n in nums):
                return True
            if nums and str(allowed_camp) not in nums:
                return True
        if RESERVED_CAMP_RE.search(vs):
            return True
    return False


def vizier_cone(source, ra, dec, radius_arcsec, allowed_camp, extra_params=None):
    params = {
        "-source": source,
        "-c": f"{ra:.7f} {dec:+.7f}",
        "-c.rs": str(radius_arcsec),
        "-out.max": "150",
        "-out.add": "_r",
        "-sort": "_r",
    }
    if extra_params:
        params.update(extra_params)
    last_err = None
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
        res = http_fetch(url, timeout=22)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["text"])
            kept = []
            tot = 0
            for tb in tables:
                rows = [rw for rw in tb["rows"] if not is_reserved_row(rw, allowed_camp)]
                if rows:
                    tot += len(rows)
                    kept.append({"table": tb["table"] or source, "n_rows": len(rows), "rows": rows[:40]})
            return {"ok": True, "source": source, "n_rows": tot, "tables": kept}
        last_err = res.get("error")
    return {"ok": False, "source": source, "error": last_err}


def check_readme_safe(cat_root):
    """Metadata-only schema check using VizieR -out.max=0 (transmits ZERO data rows!)."""
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode({"-source": cat_root, "-out.max": "0"})
        res = http_fetch(url, timeout=18)
        if res.get("ok") and "#Table" in res["text"]:
            txt = res["text"]
            mentions_res = bool(re.search(r"Campaign[s]?\s*(?:16|17|18|0-18|1-18|12-18|5-18)|\bC1[678]\b", txt, re.I))
            camp_cols = []
            tables = []
            for ln in txt.splitlines():
                if ln.startswith("#Name:"):
                    tables.append(ln.split(":", 1)[1].strip())
                if ln.startswith("#Column\t"):
                    parts = ln.split("\t")
                    if len(parts) >= 4:
                        col = parts[1].strip()
                        desc = parts[3].strip()
                        if col.lower() in ("camp", "campaign", "k2c", "cam", "c", "k2camp") or ("campaign" in desc.lower() and "k2" in desc.lower()):
                            if col not in [x[0] for x in camp_cols]:
                                camp_cols.append((col, desc[:85]))
            return {"ok": True, "tables": tables, "mentions_c16_18": mentions_res, "camp_cols": camp_cols}
    return {"ok": False}


def main():
    d1 = json.load(open("bibk7/data/01_ephem_simbad_static_aliases.json"))
    targets = d1["targets_resolved_coords"]

    # Pre-check ReadMe for any potentially multi-campaign rotation/flare/binarity catalogs
    print("[Step 3.1] ReadMe holdout check for rotation/flare/binarity catalogs...", flush=True)
    gated_cats = [
        ("Ilin2021_K2flares", "J/A+A/645/A42", "J/A+A/645/A42/flares", 60.0),
        ("Douglas2019_Praesepe", "J/ApJ/879/100", "J/ApJ/879/100", 60.0),
        ("GodoyRivera2021_OC", "J/ApJS/257/46", "J/ApJS/257/46", 60.0),
        ("Long2023_rot", "J/ApJS/268/30", "J/ApJS/268/30", 60.0),
        ("HardegreeUllman2023_bin", "J/AJ/165/267", "J/AJ/165/267/table1", 60.0),
        ("Pancino2026_binMS", "J/A+A/711/A67", "J/A+A/711/A67", 60.0),
    ]
    gate_log = {}
    approved_gated = []
    skipped_holdout = {}
    for label, root, src, rad in gated_cats:
        rm = check_readme_safe(root)
        gate_log[label] = {"root": root, "source": src, **rm}
        if not rm.get("ok"):
            skipped_holdout[src] = f"{label}: ReadMe unavailable — skipped"
            print(f"  SKIP {label}: ReadMe unavailable", flush=True)
        elif rm.get("camp_cols"):
            col = rm["camp_cols"][0][0]
            approved_gated.append((label, src, rad, col))
            print(f"  PASS {label}: server-side filter col='{col}'", flush=True)
        elif not rm.get("mentions_c16_18"):
            approved_gated.append((label, src, rad, None))
            print(f"  PASS {label}: no C16/17/18 in ReadMe", flush=True)
        else:
            skipped_holdout[src] = f"{label}: mentions C16/17/18 without server-side campaign filter — SKIPPED"
            print(f"  SKIP {label}: mentions C16/17/18 without server-side campaign filter!", flush=True)
        time.sleep(0.1)

    print("\n[Step 3.2] Auditing AAVSO VSX + VizieR variable/EB/Gaia-DR3-vari/non-RV-NSS/rotation/multiplicity...", flush=True)
    results = {}
    for t in targets:
        k, camp, ra, dec = t["key"], t["camp"], t["ra"], t["dec"]
        print(f"=== [{k}] C{camp} EPIC {t['epic']} ===", flush=True)
        tres = {"aavso_vsx_live_300arcsec": None, "vizier_var_eb_gaia_rot_mult": {}}

        # 1. AAVSO VSX live API (300" = 0.08333 deg)
        vsx_url = f"https://www.aavso.org/vsx/index.php?view=api.list&ra={ra:.6f}&dec={dec:.6f}&radius=0.08333&format=json"
        vr = http_fetch(vsx_url, timeout=25)
        if vr.get("ok"):
            try:
                vd = json.loads(vr["text"])
                vo = vd.get("VSXObjects", {}) if isinstance(vd, dict) else {}
                objs = vo.get("VSXObject", []) if isinstance(vo, dict) else []
                if isinstance(objs, dict):
                    objs = [objs]
                # Omit timing/epoch fields if any other-mission epoch exists; keep Name, OID, Type, Period, Mag, RA, Dec
                clean_objs = []
                for o in objs:
                    clean_objs.append({
                        "Name": o.get("Name"),
                        "OID": o.get("OID"),
                        "VariabilityType": o.get("VariabilityType"),
                        "Period": o.get("Period"),
                        "MaxMag": o.get("MaxMag"),
                        "MinMag": o.get("MinMag"),
                        "RA2000": o.get("RA2000"),
                        "Declination2000": o.get("Declination2000"),
                    })
                tres["aavso_vsx_live_300arcsec"] = {"ok": True, "n_objects": len(clean_objs), "objects": clean_objs}
                if clean_objs:
                    print(f"  VSX live 300\": {len(clean_objs)} -> {[(o['Name'], o['VariabilityType'], o['Period']) for o in clean_objs[:4]]}", flush=True)
            except Exception as e:
                tres["aavso_vsx_live_300arcsec"] = {"ok": False, "error": str(e)}
        else:
            tres["aavso_vsx_live_300arcsec"] = vr
        time.sleep(0.15)

        # 2. Core static variable, EB, Gaia DR3 vari & non-RV NSS, rotation, cluster, multiplicity catalogs
        catalogs = [
            ("VSX_vizier", "B/vsx/vsx", 300.0, None),
            ("GCVS", "B/gcvs/gcvs_cat", 300.0, None),
            ("ASASSN_var", "II/366/catv2021", 180.0, None),
            ("ZTF_Chen2020", "J/ApJS/249/18/table2", 180.0, None),
            ("ATLAS_Heinze2018", "J/AJ/156/241/table4", 180.0, None),
            ("CRTS_var", "J/ApJS/213/9/table3", 180.0, None),
            ("ZTF_Arevalo2026", "J/A+A/705/A247", 60.0, None),
            # Gaia DR3 static variability & non-RV NSS via VizieR (ZERO ESA Gaia TAP, ZERO RV/epoch!)
            ("GaiaDR3_EB_I358", "I/358/veb", 120.0, {"-out": "_r,Source,Rank,Freq,e_Freq,ModelType,Nparam,GeomModel"}),
            ("GaiaDR3_VarClass_I358", "I/358/vclassre", 60.0, {"-out": "_r,Source,Class,ClassSc"}),
            ("GaiaDR3_RotMod_I358", "I/358/vrm", 60.0, {"-out": "_r,Source,Prot,e_Prot,MaxAI,Nseg"}),
            ("GaiaDR3_PlanTrans_I358", "I/358/vpt", 180.0, {"-out": "_r,Source,Per,e_Per,Depth,Dur,Ntrans"}),
            ("GaiaDR3_ShortTime_I358", "I/358/vst", 60.0, {"-out": "_r,Source,Freq,Ampl,Nobs"}),
            ("GaiaDR3_NSS_astro_I357", "I/357/tboastro", 60.0, {"-out": "_r,Source,NSS,Per,e_Per,ecc,e_ecc,GoF,Signi"}),
            ("GaiaDR3_NSS_eb_I357", "I/357/tboeb", 60.0, {"-out": "_r,Source,NSS,Per,e_Per,ecc,GoF,Signi"}),
            ("GaiaDR3_NSS_acc7_I357", "I/357/acc7", 60.0, {"-out": "_r,Source,NSS,GoF,Signi"}),
            ("GaiaDR3_NSS_acc9_I357", "I/357/acc9", 60.0, {"-out": "_r,Source,NSS,GoF,Signi"}),
            ("GaiaDR3_NSS_vimfl_I357", "I/357/vimfl", 60.0, {"-out": "_r,Source,NSS,GoF,Signi"}),
            # Published TESS EB catalog (strictly omitting BJD0/timing column server-side!)
            ("Prsa2022_TESS_EB_notiming", "J/ApJS/258/16/tess-ebs", 180.0, {"-out": "_r,TIC,Per,e_Per,Morph"}),
            # K2 early variable catalogs
            ("Armstrong2015_K2var", "J/A+A/579/A19", 180.0, None),
            ("Armstrong2016_K2var", "J/MNRAS/456/2260", 180.0, None),
            # Multi-campaign K2 rotation SERVER-SIDE filtered strictly to Campaign=5 or Campaign=6
            (f"ReinholdHekker2020_C{camp}", "J/A+A/635/A43/table2", 60.0, {"Campaign": str(camp)}),
            # Open clusters (Gaia-only)
            ("CantatGaudin2018_OC", "J/A+A/618/A93", 30.0, None),
            ("CantatGaudin2020_OC", "J/A+A/640/A1", 30.0, None),
            ("HuntReffert2023_OC", "J/A+A/673/A114", 30.0, None),
            # Multiplicity / wide binaries / speckle / AO
            ("ElBadry2021_widebin", "J/MNRAS/506/2269", 30.0, None),
            ("Kervella2022_CPM", "J/A+A/657/A7/tablea3", 60.0, None),
            ("WDS_doubles", "B/wds/wds", 60.0, None),
            ("Ziegler2018_RoboAO_K2", "J/AJ/156/83", 30.0, None),
            ("Matson2018_Speckle_K2", "J/AJ/155/161", 30.0, None),
        ]
        # C5-only Praesepe rotation & binary catalogs (only for C5 targets)
        if camp == 5:
            catalogs.extend([
                ("Rebull2017_Praesepe_C5", "J/ApJ/839/92", 60.0, None),
                ("Douglas2017_Praesepe_C5", "J/ApJ/842/83", 60.0, None),
                ("Stauffer2018_young_bin_M", "J/AJ/156/275", 60.0, None),
            ])
        # Append ReadMe-approved gated catalogs
        for label, src, rad, camp_col in approved_gated:
            extra = {camp_col: str(camp)} if camp_col else None
            # For Pancino+2026, omit RV columns server-side if queried
            if label == "Pancino2026_binMS":
                extra = {"-out": "_r,GaiaDR3,Cluster,StarSample,FlagBin,FlagVar,Gmag,BP-RP"}
            catalogs.append((label, src, rad, extra))

        for label, src, rad, extra in catalogs:
            r = vizier_cone(src, ra, dec, rad, allowed_camp=camp, extra_params=extra)
            tres["vizier_var_eb_gaia_rot_mult"][label] = r
            if r.get("ok") and r.get("n_rows", 0) > 0:
                print(f"  HIT {label}: {r['n_rows']} rows -> {r['tables'][0]['rows'][:2]}", flush=True)
            time.sleep(0.06)

        results[k] = tres

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Strictly C5/C6-only holdout-blind; zero ESA Gaia TAP, zero RV/spectra/epochs; server-side campaign filtering",
        "readme_gate": gate_log,
        "skipped_for_holdout_integrity": skipped_holdout,
        "targets": results,
    }
    out_path = "bibk7/data/03_var_eb_rot_multiplicity_vizier_vsx.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
