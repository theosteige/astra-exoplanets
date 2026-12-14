#!/usr/bin/env python3
"""
Step 2: Targeted static catalog audit via CfA VizieR (vizier.cfa.harvard.edu).
Checks Gaia DR3 variability/NSS, VSX, TESS EBs, TOIs, ASAS-SN, ATLAS, ZTF,
rotation catalogs, planet/TCE catalogs, wide binaries/WDS, and Gaia DR3 180" CPM companions.
Strictly static, non-time-resolved metadata only: all epoch/timing/date/sector/RV columns
are programmatically excluded and redacted before saving.
"""

import json
import math
import os
import re
import time
import requests

HEADERS = {"User-Agent": "bibfr8-static-audit/1.0 (personal astronomical scratch metadata audit)"}
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SESSION = requests.Session()
SESSION.headers.update(HEADERS)

# Regex of forbidden timing / RV / observation-window column names to drop/redact
FORBIDDEN_COL_RE = re.compile(
    r"(^|_)(t0|ep|epoch|bjd|hjd|mjd|jd|time|date|obs\d*|sector|sectors|dur|t14|t23|"
    r"rv|vrad|v_rad|gamma|k1|k2|vsini_err|nobs|ntrans|tstart|tstop|tmin|tmax|tc|"
    r"tprim|tsec|phase|phi|lc|spec|cadence|window|coverage)(_|$|\d)",
    re.IGNORECASE,
)

# Catalogs queried at 60 arcsec (primary + neighbors for blend/neighbor traps)
NEIGHBOR_CATALOGS = [
    ("gaia_vclassre", "I/358/vclassre"),
    ("gaia_vrm", "I/358/vrm"),
    ("gaia_veb", "I/358/veb"),
    ("gaia_vshort", "I/358/vshort"),
    ("gaia_varisum", "I/358/varisum"),
    ("gaia_nss", "I/357"),
    ("vsx", "B/vsx/vsx"),
    ("tess_ebs_prsa22", "J/ApJS/258/16/tess-ebs"),
    ("toi_guerrero21", "J/ApJS/254/39"),
    ("asassn_var", "II/366/catv2021"),
    ("atlas_var", "J/AJ/156/241/table4"),
    ("ztf_var_chen20", "J/ApJS/249/18/table2"),
    ("tess_var_fetherolf23", "J/ApJS/268/4"),
]

# Additional specialized rotation / multiplicity / planet catalogs queried at 10 arcsec
PRIMARY_EXTRA_CATALOGS = [
    ("elbadry21_wb", "J/MNRAS/506/2269/catalog"),
    ("wds", "B/wds/wds"),
    ("superwide20", "J/ApJS/247/66"),
    ("kervella22_pma", "J/A+A/657/A7"),
    ("brandt21_hgca", "J/ApJS/254/42"),
    ("winters19_mdwarf", "J/AJ/157/216"),
    ("tokovinin_msc", "J/ApJS/235/6"),
    ("newton16_mearth", "J/ApJ/821/93"),
    ("newton18_mearth_s", "J/AJ/156/217"),
    ("medina20_mdwarf", "J/ApJ/905/107"),
    ("medina22_mdwarf", "J/ApJ/935/104"),
    ("lu22_ztf_rot", "J/AJ/164/251"),
    ("holcomb22_rot", "J/ApJ/936/138"),
    ("cantomartins20_rot", "J/AJ/160/90"),
    ("kounkel22_rot", "J/ApJ/927/31"),
    ("claytor24_rot", "J/ApJ/969/139"),
    ("colman24_rot", "J/ApJS/272/30"),
    ("pass23_rot", "J/AJ/166/11"),
    ("pass24_rot", "J/AJ/168/74"),
    ("howard21_tess", "J/ApJS/259/33"),
    ("magaudda22_rot", "J/A+A/650/A188"),
    ("montalto20_tess", "J/MNRAS/498/1726"),
    ("olmschenk21_tess", "J/AJ/161/147"),
    ("kunimoto22_tess", "J/AJ/163/290"),
    ("eisner21_pht", "J/MNRAS/501/4669"),
    ("melton24_tess", "J/AJ/167/233"),
    ("tey23_tess", "J/AJ/165/265"),
    ("popinchalk23_tuchor", "J/ApJ/945/114"),
]


def is_safe_col(col):
    c = col.strip()
    if not c:
        return False
    # Redact any column whose name looks like epoch/timing/date/duration/sector/RV/obs
    cl = c.lower()
    if FORBIDDEN_COL_RE.search(cl):
        return False
    for bad in (
        "bjd", "hjd", "mjd", "epoch", "tzero", "t_0", "vrad", "rv_", "_rv",
        "radial", "obs1", "obs2", "sector", "tmid", "tref", "tper",
        "time", "dur", "nobs", "ntrans", "tstart", "tstop", "tmin", "tmax",
        "date", "cadence", "window", "coverage",
    ):
        if bad in cl:
            return False
    return True


def parse_asu_multi(text):
    """Parse VizieR ASU-TSV potentially containing multiple tables."""
    results = []
    lines = text.splitlines()
    cur_table = None
    cur_title = None
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("#Name:"):
            cur_table = line.split(":", 1)[1].strip()
            i += 1
            continue
        if line.startswith("#Title:"):
            cur_title = line.split(":", 1)[1].strip()
            i += 1
            continue
        if not line or line.startswith("#"):
            i += 1
            continue
        if i + 2 < len(lines) and lines[i + 2].strip() and set(lines[i + 2].replace("\t", "").strip()) <= {"-"}:
            headers = [h.strip() for h in line.split("\t")]
            i += 3
            rows = []
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
                vals = [v.strip() for v in lines[i].split("\t")]
                raw_row = dict(zip(headers, vals))
                safe_row = {}
                redacted = []
                for k, v in raw_row.items():
                    if is_safe_col(k):
                        if v != "":
                            safe_row[k] = v
                    else:
                        if v != "":
                            redacted.append(k)
                if redacted:
                    safe_row["_redacted_cols"] = redacted
                rows.append(safe_row)
                i += 1
            if rows:
                results.append({"table": cur_table, "title": cur_title, "rows": rows})
        else:
            i += 1
    return results


def vizier_query_group(sources, c_str, radius_arcsec, max_rows=20, sleep_s=0.45):
    time.sleep(sleep_s)
    params = {
        "-source": ",".join(sources),
        "-c": c_str,
        "-c.rs": str(radius_arcsec),
        "-out.max": str(max_rows),
        "-out.add": "_r",
        "-sort": "_r",
    }
    r = SESSION.get(VIZIER_ASU, params=params, timeout=40)
    r.raise_for_status()
    return parse_asu_multi(r.text)


def vizier_gaia_180as(c_str, sleep_s=0.45):
    """Query Gaia DR3 static astrometry within 180 arcsec to test wide CPM companions."""
    time.sleep(sleep_s)
    params = {
        "-source": "I/355/gaiadr3",
        "-c": c_str,
        "-c.rs": "180",
        "-out": "_r,Source,RAdeg,DEdeg,Plx,e_Plx,pmRA,pmDE,RUWE,NSS,VarFlag,Gmag,BP-RP",
        "-out.max": "200",
        "-sort": "_r",
    }
    r = SESSION.get(VIZIER_ASU, params=params, timeout=40)
    r.raise_for_status()
    tables = parse_asu_multi(r.text)
    return tables[0]["rows"] if tables else []


def ffloat(val):
    try:
        return float(val)
    except Exception:
        return None


def find_cpm_companions(primary, gaia_180):
    """Check Gaia DR3 stars within 180 arcsec for common parallax & proper motion."""
    if not primary:
        return []
    p_src = str(primary.get("Source", "")).strip()
    p_plx = ffloat(primary.get("Plx"))
    p_eplx = ffloat(primary.get("e_Plx")) or 0.05
    p_pmra = ffloat(primary.get("pmRA"))
    p_pmde = ffloat(primary.get("pmDE"))
    if p_plx is None or p_pmra is None or p_pmde is None:
        return []
    p_pm_tot = math.hypot(p_pmra, p_pmde)
    matches = []
    for row in gaia_180:
        src = str(row.get("Source", "")).strip()
        if src == p_src:
            continue
        plx = ffloat(row.get("Plx"))
        eplx = ffloat(row.get("e_Plx")) or 0.2
        pmra = ffloat(row.get("pmRA"))
        pmde = ffloat(row.get("pmDE"))
        sep = ffloat(row.get("_r"))
        if plx is None or pmra is None or pmde is None or sep is None:
            continue
        dplx_sig = abs(plx - p_plx) / math.hypot(p_eplx, eplx)
        dpm = math.hypot(pmra - p_pmra, pmde - p_pmde)
        # Generous CPM screening threshold: delta_plx < 5 sigma (or within 25%) and delta_pm < max(10 mas/yr, 25% of pm)
        if (dplx_sig < 5.0 or abs(plx - p_plx) / max(p_plx, 1.0) < 0.20) and dpm < max(10.0, 0.25 * p_pm_tot):
            dist_pc = 1000.0 / p_plx if p_plx > 0 else None
            proj_au = round(sep * dist_pc, 1) if dist_pc else None
            matches.append({
                "Source": src,
                "sep_arcsec": sep,
                "proj_sep_AU": proj_au,
                "Plx": plx,
                "e_Plx": eplx,
                "dplx_sigma": round(dplx_sig, 2),
                "pmRA": pmra,
                "pmDE": pmde,
                "dpm_mas_yr": round(dpm, 2),
                "Gmag": row.get("Gmag"),
                "BP-RP": row.get("BP-RP"),
                "RUWE": row.get("RUWE"),
                "NSS": row.get("NSS"),
                "VarFlag": row.get("VarFlag"),
            })
    return matches


def main():
    with open("data/01_cds_resolve.json", "r", encoding="utf-8") as f:
        step1 = json.load(f)

    out = {"targets": [], "errors": []}
    neigh_sources = [s for _, s in NEIGHBOR_CATALOGS]
    extra_sources = [s for _, s in PRIMARY_EXTRA_CATALOGS]

    for t in step1["targets"]:
        tic = t["tic"]
        tm = t["twomass"]
        m = re.match(r"^(\d{2})(\d{2})(\d{2})(\d{2})([+-])(\d{2})(\d{2})(\d{2})(\d)$", tm)
        rh, rm, rs, rcs, sign, dd, dm, ds, dds = m.groups()
        c_str = f"{rh} {rm} {rs}.{rcs} {sign}{dd} {dm} {ds}.{dds}"

        rec = {
            "tic": tic,
            "gaia_resolved": t["gaia_resolved"],
            "twomass": tm,
            "p_prov": t["p_prov"],
            "vizier_60as_var_eb_nss": [],
            "vizier_10as_rot_mult_planet": [],
            "gaia_180as_cpm_candidates": [],
        }

        try:
            rec["vizier_60as_var_eb_nss"] = vizier_query_group(neigh_sources, c_str, 60, max_rows=15)
        except Exception as e:
            out["errors"].append({"step": f"neigh_60as_{tic}", "error": str(e)})

        try:
            rec["vizier_10as_rot_mult_planet"] = vizier_query_group(extra_sources, c_str, 10, max_rows=10)
        except Exception as e:
            out["errors"].append({"step": f"extra_10as_{tic}", "error": str(e)})

        # Also check El-Badry+2021 wide binary catalog at 15 arcsec & Gaia DR3 180 arcsec CPM
        try:
            g180 = vizier_gaia_180as(c_str)
            rec["gaia_180as_total_sources"] = len(g180)
            rec["gaia_180as_cpm_candidates"] = find_cpm_companions(t.get("gaiadr3_primary"), g180)
        except Exception as e:
            out["errors"].append({"step": f"gaia_180as_{tic}", "error": str(e)})

        out["targets"].append(rec)
        n60 = sum(len(tbl["rows"]) for tbl in rec["vizier_60as_var_eb_nss"])
        n10 = sum(len(tbl["rows"]) for tbl in rec["vizier_10as_rot_mult_planet"])
        ncpm = len(rec["gaia_180as_cpm_candidates"])
        print(f"TIC {tic}: 60as_hits={n60} ({len(rec['vizier_60as_var_eb_nss'])} tables), "
              f"10as_extra_hits={n10} ({len(rec['vizier_10as_rot_mult_planet'])} tables), "
              f"CPM_180as={ncpm}")

    with open("data/02_vizier_catalogs.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Done. Errors: {len(out['errors'])}")
    for e in out["errors"]:
        print("  ERR:", e)


if __name__ == "__main__":
    main()
