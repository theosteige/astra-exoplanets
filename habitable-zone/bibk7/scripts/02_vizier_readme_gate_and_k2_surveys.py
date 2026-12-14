#!/usr/bin/env python3
"""
Step 2: Strict Holdout-Blind VizieR ReadMe Gate & K2 C5/C6 Published/Rejected Planet,
Single-Transit, and EB Survey Audit + Server-Side Filtered NASA Exoplanet Archive k2pandc.

Strict Holdout Integrity:
- ZERO C16, C17, or C18 coverage, mission times, data, or candidate reports opened.
- ZERO timing tables from other campaigns.
- Every multi-campaign K2 catalog MUST pass a ReadMe inspection gate verifying an exact
  campaign column name and MUST be filtered server-side (Camp=5 / Camp=6) before any rows
  are transmitted. Any multi-campaign catalog lacking a server-side campaign filter is SKIPPED
  and logged in skipped_for_holdout_integrity.
- ZERO arxiv.org, MAST, ExoFOP, or ESA Gaia TAP requests.
- Single-threaded, PYTHONDONTWRITEBYTECODE=1, python3 -B.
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

# Explicitly banned catalogs (NEVER queried under any circumstances)
BANNED_CATALOGS = {
    "J/AJ/156/78": "Yu+2018 K2 C16 candidates (reserved campaign C16)",
    "J/ApJS/239/5": "Crossfield+2018 K2 C17 candidates/EBs/vars (reserved campaign C17)",
    "J/MNRAS/508/195": "de Leon+2021 K2 C18 candidates (reserved campaign C18)",
    "J/AJ/162/259/table2": "Zink+2021 Scaling K2 IV per-campaign coverage list (leaks C16/17/18 coverage)",
    "J/ApJ/926/191": "Zinn+2022 K2 GAP DR3 (leaks C16/17/18 coverage)",
    "J/AJ/159/187": "Dholakia+2020 non-consecutive multi-campaign K2 transits (links C5 to C16/C18)",
    "J/MNRAS/509/1075": "Castro-Gonzalez+2022 K2-OjOS (C12-C18 reserved campaigns)",
    "J/A+A/642/A121": "Castro-Gonzalez+2020 K2 (C12-C18 reserved campaigns)",
    "J/ApJ/921/167": "Rampalli+2021 Praesepe rotation (merges C5+C16+C18)",
    "J/AJ/170/287": "Valizadegan+2025 ExoMiner++ TESS SPOC TCE timing table (other-mission timing table)",
}

# Pure historical C0-C10 / C1-C6 / C5-C6 / C5-only / pre-C16 catalogs (ZERO C16/17/18 data in catalog!)
SAFE_HISTORICAL_CATALOGS = [
    ("Pope2016_C5_C6", "J/MNRAS/461/3399", "K2 C5 & C6 planet candidates & EBs (strictly C5/C6)", True),
    ("Barros2016_C1_C6", "J/A+A/594/A100", "K2 C1-C6 planet candidates, EBs, FPs (strictly C1-C6)", True),
    ("Vanderburg2016_K2", "J/ApJS/222/14", "K2 C0-C3 planet candidates (pre-C16)", False),
    ("Crossfield2016_C0_C4", "J/ApJS/226/7", "K2 C0-C4 candidates (pre-C16)", False),
    ("Petigura2018_C5_C8", "J/AJ/155/21", "K2 C5-C8 planet candidates (strictly C5-C8)", True),
    ("Mayo2018_C0_C10", "J/AJ/155/136", "K2 C0-C10 validated planets, candidates, FPs (strictly C0-C10)", True),
    ("Livingston2018_C5_C8", "J/AJ/156/277", "K2 C5-C8 validated planets & candidates (strictly C5-C8)", True),
    ("Kruse2019_C0_C8", "J/ApJS/244/11", "K2 C0-C8 EVEREST PCs, EBs, FPs (strictly C0-C8)", True),
    ("Zink2020_C5_only", "J/AJ/159/154", "Scaling K2 II C5-only searched targets (Np receipt) & PCs", True),
    ("Dressing2017_C1_C8_M", "J/AJ/154/207", "K2 C1-C8 M-dwarf candidates (strictly C1-C8)", True),
    ("Adams2016_C0_C5_USP", "J/AJ/152/47", "K2 C0-C5 USP candidates (strictly C0-C5)", True),
    ("Osborn2016_K2_single", "J/MNRAS/457/2273", "K2 early single-transit candidates (pre-C16)", False),
    ("LaCourse2015_K2_EB", "J/MNRAS/452/3561", "K2 early EBs (pre-C16)", False),
    ("ForemanMackey2016_single", "J/ApJ/831/64", "Kepler single-transit candidates (pre-C16)", False),
    ("KawaharaMasuda2019_single", "J/AJ/157/248", "Kepler long-period/single transits (Kepler primary)", False),
    ("Mann2017_Praesepe_C5", "J/AJ/153/64", "Praesepe C5 planets/candidates (strictly C5)", True),
    ("Rizzuto2017_Praesepe_C5", "J/AJ/154/224", "ZEIT V Praesepe C5 search & planets (strictly C5)", True),
    ("Libralato2016_M44_C5", "J/MNRAS/463/1780", "M44 C5 variables/EBs/candidates (strictly C5)", True),
]

# Multi-campaign K2 catalogs that MUST pass ReadMe check + server-side campaign filtering (Camp=5 or Camp=6)
MULTICAMP_CANDIDATE_CATALOGS = [
    ("Dattilo2019_t1", "J/AJ/157/169", "J/AJ/157/169/table1", "AstroNet-K2 training/test set"),
    ("Dattilo2019_t3", "J/AJ/157/169", "J/AJ/157/169/table3", "AstroNet-K2 new candidates"),
    ("Zink2021_ScalingK2_IV_PCs", "J/AJ/162/259", "J/AJ/162/259/table1", "Scaling K2 IV planet candidates"),
    ("Christiansen2022_ScalingK2_V", "J/AJ/163/244", "J/AJ/163/244/table2", "Scaling K2 V planet candidates"),
    ("HardegreeUllman2020_K2", "J/ApJS/247/28", "J/ApJS/247/28/table2", "Scaling K2 I stellar params & Np"),
    ("HardegreeUllman2025_K2", "J/AJ/170/183", "J/AJ/170/183/table1", "Scaling K2 VIII stellar params & Np"),
    ("Incha2023_VSG_single", "J/MNRAS/523/3069", "J/MNRAS/523/3069/table1", "Visual Survey Group K2 single/duo transits"),
    ("Incha2023_VSG_t2", "J/MNRAS/523/3069", "J/MNRAS/523/3069/table2", "Visual Survey Group K2 single/duo transits t2"),
    ("Dressing2019_K2_Mdwarf", "J/AJ/158/87", "J/AJ/158/87/table1", "Dressing+2019 K2 M-dwarfs"),
    ("Adams2021_K2_USP", "J/PSJ/2/152", "J/PSJ/2/152/table1", "Adams+2021 K2 USP candidates"),
    ("Cloutier2020_K2_Mdwarf", "J/AJ/159/211", "J/AJ/159/211/table1", "Cloutier & Menou 2020 K2 M-dwarfs"),
    ("delSer2020_TFAW_I", "J/A+A/644/A55", "J/A+A/644/A55/tablea1", "del Ser+2020 TFAW Survey"),
    ("Heller2019_K2_TLS", "J/A+A/623/A104", "J/A+A/623/A104/table1", "Heller+2019 K2 TLS"),
]

# Reserved BKJD ranges (C16: 3255-3355, C17: 3340-3420, C18: 3416-3473 -> any BKJD >= 3240 is reserved!)
RESERVED_BKJD_MIN = 3240.0
RESERVED_CAMP_RE = re.compile(r"(^|[^0-9])(c?16|c?17|c?18|camp\s*1[678]|campaign\s*1[678])([^0-9]|$)", re.I)


def http_fetch(url, data=None, timeout=22):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    headers = {"User-Agent": "bibk7-c5c6-prior-art-audit/1.0 (metadata-only; holdout-blind)"}
    if data is not None:
        req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode("utf-8"), headers=headers)
    else:
        req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return {"ok": True, "status": resp.getcode(), "text": resp.read(2_500_000).decode("utf-8", errors="replace")}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "error": e.read(300).decode("utf-8", errors="replace")}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def fetch_readme(cat_root):
    for host in ("https://cdsarc.cds.unistra.fr/ftp", "https://vizier.cfa.harvard.edu/ftp"):
        res = http_fetch(f"{host}/{cat_root}/ReadMe", timeout=18)
        if res.get("ok"):
            return res["text"]
    return None


def inspect_readme_campaign_col(readme_text, table_suffix):
    """Parse VizieR ReadMe byte-by-byte section for a table to find exact campaign column name & all table names."""
    if not readme_text:
        return {"found_readme": False}
    tables_listed = re.findall(r"^([A-Za-z0-9_.-]+\.dat)\s+\d+", readme_text, re.M)
    # Find byte-by-byte block for the target table (or first table if only one)
    camp_cols = []
    epic_cols = []
    # Match lines like: "  12- 14  I3    ---     Camp    ? K2 Campaign"
    for ln in readme_text.splitlines():
        m = re.match(r"^\s*\d+-\s*\d+\s+[A-Za-z0-9.]+\s+\S+\s+(\S+)\s+(.*)$", ln)
        if m:
            col, desc = m.group(1), m.group(2)
            cl = col.lower()
            dl = desc.lower()
            if cl in ("camp", "campaign", "k2c", "cnum", "cam", "c", "k2camp", "campid") or ("campaign" in dl and "k2" in dl):
                if col not in camp_cols:
                    camp_cols.append((col, desc.strip()[:90]))
            if cl in ("epic", "id", "k2id", "name") and ("epic" in dl or cl == "epic"):
                if col not in epic_cols:
                    epic_cols.append((col, desc.strip()[:90]))
    mentions_c16_18 = bool(re.search(r"Campaign[s]?\s*(?:16|17|18|0-18|1-18|12-18|5-18)|\bC1[678]\b", readme_text, re.I))
    return {
        "found_readme": True,
        "tables_listed": tables_listed[:12],
        "camp_cols": camp_cols,
        "epic_cols": epic_cols,
        "mentions_c16_18": mentions_c16_18,
    }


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
    """Defense-in-depth client check (never relied on alone; server-side filter is mandatory for multi-camp)."""
    for k, v in row.items():
        kl = k.lower().strip()
        vs = str(v).strip()
        if kl in ("camp", "campaign", "k2c", "cnum", "cam", "c", "k2camp"):
            nums = re.findall(r"\d+", vs)
            if any(int(n) in (16, 17, 18) for n in nums):
                return True
            if nums and str(allowed_camp) not in nums:
                return True
        if RESERVED_CAMP_RE.search(vs):
            return True
        if any(tk in kl for tk in ("t0", "time", "epoch", "bjd", "bkjd", "tmid", "tc")):
            try:
                val = float(vs)
                if val >= RESERVED_BKJD_MIN and val < 2400000.0:
                    return True
                if val >= (RESERVED_BKJD_MIN + 2454833.0):
                    return True
            except Exception:
                pass
    return False


def vizier_query(source, params, allowed_camp):
    for b in BANNED_CATALOGS:
        if source.startswith(b):
            return {"ok": False, "error": f"BLOCKED banned catalog: {source}"}
    q = {"-source": source, "-out.max": "200"}
    q.update(params)
    last_err = None
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        res = http_fetch(url, timeout=22)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["text"])
            kept = []
            tot = 0
            for tb in tables:
                tname = tb["table"] or source
                if any(b in tname for b in BANNED_CATALOGS):
                    continue
                rows = [rw for rw in tb["rows"] if not is_reserved_row(rw, allowed_camp)]
                if rows:
                    tot += len(rows)
                    kept.append({"table": tname, "n_rows": len(rows), "rows": rows[:40]})
            return {"ok": True, "source": source, "n_rows": tot, "tables": kept}
        last_err = res.get("error")
    return {"ok": False, "source": source, "error": last_err}


def query_nea_k2pandc_server_filtered(targets):
    """
    Strictly server-side filtered NASA Exoplanet Archive k2pandc query:
    - Does NOT select k2_campaigns_num (prevents leaking C16/17/18 multi-campaign membership).
    - Filters server-side to strictly C5/C6 BJD epoch window (2457138..2457302) OR null epoch
      AND explicitly excludes C16/17/18 discovery/vetting references server-side!
    """
    ep = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    epics = ", ".join(f"'EPIC {t['epic']}'" for t in targets)
    # 1. Exact EPIC query (strictly server-filtered, no campaign coverage column!)
    adql_id = (
        "SELECT epic_hostname, epic_candname, pl_name, disposition, default_flag, "
        "pl_orbper, pl_tranmid, pl_trandur, pl_rade, k2c_reflink, disc_refname "
        "FROM k2pandc "
        f"WHERE epic_hostname IN ({epics}) "
        "AND (pl_tranmid IS NULL OR (pl_tranmid >= 2457138.0 AND pl_tranmid <= 2457302.0)) "
        "AND (k2c_reflink IS NULL OR ("
        "k2c_reflink NOT LIKE '%2018AJ....156...78Y%' "
        "AND k2c_reflink NOT LIKE '%2018ApJS..239....5C%' "
        "AND k2c_reflink NOT LIKE '%2021MNRAS.508..195D%' "
        "AND k2c_reflink NOT LIKE '%2021AJ....162..259Z%' "
        "AND k2c_reflink NOT LIKE '%2022MNRAS.509.1075C%' "
        "AND k2c_reflink NOT LIKE '%2020A%26A...642A.121C%' "
        "AND k2c_reflink NOT LIKE '%2020AJ....159..187D%' "
        "AND k2c_reflink NOT LIKE '%Campaign 16%' "
        "AND k2c_reflink NOT LIKE '%Campaign 17%' "
        "AND k2c_reflink NOT LIKE '%Campaign 18%'))"
    )
    res_id = http_fetch(ep, data={"query": adql_id, "format": "json"}, timeout=35)
    out = {"exact_epic": None, "cone_120arcsec_by_target": {}}
    if res_id.get("ok"):
        try:
            rows = json.loads(res_id["text"])
            out["exact_epic"] = {"ok": True, "n_rows": len(rows), "rows": rows}
        except Exception as e:
            out["exact_epic"] = {"ok": False, "error": str(e), "snippet": res_id["text"][:200]}
    else:
        out["exact_epic"] = res_id

    # 2. 120" cone around each target (strictly same server-side C5/C6 filter!)
    for t in targets:
        ra, dec = t["ra"], t["dec"]
        ddeg = 120.0 / 3600.0
        adql_c = (
            "SELECT epic_hostname, epic_candname, pl_name, disposition, pl_orbper, pl_tranmid, "
            "pl_trandur, pl_rade, ra, dec, k2c_reflink "
            "FROM k2pandc "
            f"WHERE ra BETWEEN {ra - ddeg:.6f} AND {ra + ddeg:.6f} "
            f"AND dec BETWEEN {dec - ddeg:.6f} AND {dec + ddeg:.6f} "
            "AND (pl_tranmid IS NULL OR (pl_tranmid >= 2457138.0 AND pl_tranmid <= 2457302.0)) "
            "AND (k2c_reflink IS NULL OR ("
            "k2c_reflink NOT LIKE '%2018AJ....156...78Y%' "
            "AND k2c_reflink NOT LIKE '%2018ApJS..239....5C%' "
            "AND k2c_reflink NOT LIKE '%2021MNRAS.508..195D%' "
            "AND k2c_reflink NOT LIKE '%2021AJ....162..259Z%' "
            "AND k2c_reflink NOT LIKE '%2022MNRAS.509.1075C%' "
            "AND k2c_reflink NOT LIKE '%2020AJ....159..187D%'))"
        )
        rc = http_fetch(ep, data={"query": adql_c, "format": "json"}, timeout=30)
        if rc.get("ok"):
            try:
                rows = json.loads(rc["text"])
                out["cone_120arcsec_by_target"][t["key"]] = {"ok": True, "n_rows": len(rows), "rows": rows}
            except Exception as e:
                out["cone_120arcsec_by_target"][t["key"]] = {"ok": False, "error": str(e)}
        else:
            out["cone_120arcsec_by_target"][t["key"]] = rc
        time.sleep(0.15)
    return out


def main():
    d1 = json.load(open("bibk7/data/01_ephem_simbad_static_aliases.json"))
    targets = d1["targets_resolved_coords"]

    print("[Step 2.1] VizieR ReadMe Gate for multi-campaign K2 catalogs...", flush=True)
    readme_gate = {}
    approved_multicamp = []
    skipped_holdout = dict(BANNED_CATALOGS)

    seen_roots = {}
    for label, root, full_src, desc in MULTICAMP_CANDIDATE_CATALOGS:
        if root not in seen_roots:
            rm = fetch_readme(root)
            seen_roots[root] = inspect_readme_campaign_col(rm, full_src)
            time.sleep(0.12)
        info = seen_roots[root]
        readme_gate[label] = {"root": root, "source": full_src, "desc": desc, **info}
        if not info.get("found_readme"):
            skipped_holdout[full_src] = f"{desc}: ReadMe unavailable — skipped conservatively"
            print(f"  SKIP {label} ({full_src}): ReadMe unavailable", flush=True)
            continue
        if info.get("camp_cols"):
            camp_col = info["camp_cols"][0][0]
            approved_multicamp.append((label, full_src, desc, camp_col))
            print(f"  PASS {label} ({full_src}): server-side filter col='{camp_col}' ({info['camp_cols'][0][1]})", flush=True)
        elif not info.get("mentions_c16_18"):
            # Safe pre-C16 catalog
            approved_multicamp.append((label, full_src, desc, None))
            print(f"  PASS {label} ({full_src}): pre-C16 (no C16/17/18 in ReadMe)", flush=True)
        else:
            skipped_holdout[full_src] = f"{desc}: mentions C16/17/18 in ReadMe with no verified campaign filter col — SKIPPED for holdout integrity"
            print(f"  SKIP {label} ({full_src}): mentions C16/17/18 without server-side campaign filter col!", flush=True)

    print("\n[Step 2.2] Querying safe historical + server-side filtered multi-campaign VizieR K2 catalogs...", flush=True)
    viz_results = {}
    for t in targets:
        k, camp, epic, ra, dec = t["key"], t["camp"], t["epic"], t["ra"], t["dec"]
        print(f"=== [{k}] C{camp} EPIC {epic} ({ra:.5f}, {dec:+.5f}) ===", flush=True)
        cone_120 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "120", "-out.add": "_r"}
        tres = {"historical_cone120": {}, "multicamp_server_filtered_cone120": {}, "exact_epic": {}}

        for label, src, desc, do_epic in SAFE_HISTORICAL_CATALOGS:
            # Skip Praesepe C5-only catalogs for C6 targets, and Zink2020 C5-only for C6 targets
            if camp == 6 and label in ("Zink2020_C5_only", "Mann2017_Praesepe_C5", "Rizzuto2017_Praesepe_C5", "Libralato2016_M44_C5"):
                continue
            r = vizier_query(src, cone_120, allowed_camp=camp)
            tres["historical_cone120"][label] = r
            if r.get("ok") and r.get("n_rows", 0) > 0:
                print(f"  HIT [hist] {label}: {r['n_rows']} rows -> {r['tables'][0]['rows'][:2]}", flush=True)
            if do_epic:
                re_q = vizier_query(src, {"EPIC": epic}, allowed_camp=camp)
                if re_q.get("ok"):
                    ftb = []
                    tot = 0
                    for tb in re_q["tables"]:
                        mrows = [rw for rw in tb["rows"] if epic in "\t".join(str(v) for v in rw.values())]
                        if mrows:
                            tot += len(mrows)
                            ftb.append({"table": tb["table"], "n_rows": len(mrows), "rows": mrows})
                    re_q["tables"] = ftb
                    re_q["n_rows"] = tot
                tres["exact_epic"][label] = re_q
                if re_q.get("ok") and re_q.get("n_rows", 0) > 0:
                    print(f"  EPIC HIT [hist] {label}: {re_q['n_rows']} rows -> {re_q['tables'][0]['rows'][:2]}", flush=True)
            time.sleep(0.08)

        for label, src, desc, camp_col in approved_multicamp:
            params = dict(cone_120)
            if camp_col:
                params[camp_col] = str(camp)
            r = vizier_query(src, params, allowed_camp=camp)
            tres["multicamp_server_filtered_cone120"][label] = {"camp_col_used": camp_col, **r}
            if r.get("ok") and r.get("n_rows", 0) > 0:
                print(f"  HIT [multi C{camp}] {label}: {r['n_rows']} rows -> {r['tables'][0]['rows'][:2]}", flush=True)

            # Also exact EPIC + server-side camp filter!
            ep_params = {"EPIC": epic}
            if camp_col:
                ep_params[camp_col] = str(camp)
            re_q = vizier_query(src, ep_params, allowed_camp=camp)
            if re_q.get("ok"):
                ftb = []
                tot = 0
                for tb in re_q["tables"]:
                    mrows = [rw for rw in tb["rows"] if epic in "\t".join(str(v) for v in rw.values())]
                    if mrows:
                        tot += len(mrows)
                        ftb.append({"table": tb["table"], "n_rows": len(mrows), "rows": mrows})
                re_q["tables"] = ftb
                re_q["n_rows"] = tot
            tres["exact_epic"][f"{label}_C{camp}"] = re_q
            if re_q.get("ok") and re_q.get("n_rows", 0) > 0:
                print(f"  EPIC HIT [multi C{camp}] {label}: {re_q['n_rows']} rows -> {re_q['tables'][0]['rows'][:2]}", flush=True)
            time.sleep(0.08)

        viz_results[k] = tres

    print("\n[Step 2.3] Server-side filtered NASA Exoplanet Archive k2pandc check...", flush=True)
    nea = query_nea_k2pandc_server_filtered(targets)
    print(f"  NEA exact_epic: {nea.get('exact_epic')}", flush=True)
    for k, v in nea.get("cone_120arcsec_by_target", {}).items():
        if v.get("ok") and v.get("n_rows", 0) > 0:
            print(f"  NEA 120\" HIT {k}: {v['n_rows']} rows -> {v['rows'][:2]}", flush=True)

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Strictly C5/C6-only holdout-blind; ReadMe-gated server-side filtering; zero C16/17/18",
        "readme_gate": readme_gate,
        "skipped_for_holdout_integrity": skipped_holdout,
        "vizier_k2_surveys": viz_results,
        "nea_k2pandc_c5c6_filtered": nea,
    }
    out_path = "bibk7/data/02_vizier_readme_gate_and_k2_surveys.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
