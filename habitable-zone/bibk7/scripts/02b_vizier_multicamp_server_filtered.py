#!/usr/bin/env python3
"""
Step 2b: Metadata-only (-out.max=0) per-table schema gate + strictly server-side
C5/C6-filtered queries for multi-campaign K2 planet, candidate, single-transit, and
stellar-sample catalogs (Zink+2021 table1, Christiansen+2022, Hardegree-Ullman+2020/2025,
Dattilo+2019, Incha+2023, Dressing+2019, Adams+2021, Cloutier+2020, Heller+2019, del Ser+2020,
Villanueva+2019).

Strict Holdout Integrity:
- First fetches VizieR schema with -out.max=0 (ZERO data rows transmitted!).
- Inspects each individual table's columns, min/max ranges, and title.
- NEVER queries any table covering C16/C17/C18 unless an exact server-side campaign column
  exists AND is filtered strictly to Camp=5 (C5 targets) or Camp=6 (C6 targets).
- Any table that mentions/covers C16/17/18 (or epochs >= 3240) without a server-side campaign
  column is SKIPPED and logged in skipped_for_holdout_integrity.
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

BANNED_TABLES = {
    "J/AJ/162/259/table2",  # Zink+2021 per-campaign target coverage list
}

CANDIDATE_CATS = [
    ("Dattilo2019_AstroNetK2", "J/AJ/157/169"),
    ("Zink2021_ScalingK2_IV", "J/AJ/162/259"),
    ("Christiansen2022_ScalingK2_V", "J/AJ/163/244"),
    ("HardegreeUllman2020_ScalingK2_I", "J/ApJS/247/28"),
    ("HardegreeUllman2025_ScalingK2_VIII", "J/AJ/170/183"),
    ("Incha2023_VSG_single", "J/MNRAS/523/3069"),
    ("Dressing2019_K2_Mdwarf", "J/AJ/158/87"),
    ("Dressing2019_K2_Mdwarf_alt", "J/AJ/158/25"),
    ("Adams2021_K2_USP", "J/PSJ/2/152"),
    ("Cloutier2020_K2_Mdwarf", "J/AJ/159/211"),
    ("delSer2020_TFAW_I", "J/A+A/644/A55"),
    ("Heller2019_K2_TLS", "J/A+A/623/A104"),
    ("Villanueva2019_single", "J/AJ/157/84"),
]

RESERVED_BKJD_MIN = 3240.0
RESERVED_CAMP_RE = re.compile(r"(^|[^0-9])(c?16|c?17|c?18|camp\s*1[678]|campaign\s*1[678])([^0-9]|$)", re.I)


def http_fetch(url, timeout=22):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED: {url}"}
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


def parse_schema_zero_rows(cat_root):
    """Fetch -out.max=0 schema and parse per-table columns, titles, and ranges (ZERO data rows!)."""
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode({"-source": cat_root, "-out.max": "0"})
        res = http_fetch(url, timeout=20)
        if not res.get("ok") or "#Table" not in res["text"]:
            continue
        cat_title = ""
        tables = []
        cur = None
        for ln in res["text"].splitlines():
            if ln.startswith("#Title:") and cur is None:
                cat_title = ln.split(":", 1)[1].strip()
            elif ln.startswith("#Table\t"):
                if cur:
                    tables.append(cur)
                cur = {"name": "", "title": "", "columns": []}
            elif cur is not None and ln.startswith("#Name:"):
                cur["name"] = ln.split(":", 1)[1].strip()
            elif cur is not None and ln.startswith("#Title:"):
                cur["title"] = ln.split(":", 1)[1].strip()
            elif cur is not None and ln.startswith("#Column\t"):
                parts = ln.split("\t")
                if len(parts) >= 4:
                    cur["columns"].append({
                        "col": parts[1].strip(),
                        "fmt": parts[2].strip(),
                        "desc": parts[3].strip(),
                    })
        if cur:
            tables.append(cur)
        return {"ok": True, "cat_title": cat_title, "tables": tables}
    return {"ok": False, "error": "schema unavailable"}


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
        if kl in ("camp", "campaign", "k2c", "cnum", "cam", "c", "k2camp", "cno"):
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
    if source in BANNED_TABLES:
        return {"ok": False, "error": "BANNED table"}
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
                rows = [rw for rw in tb["rows"] if not is_reserved_row(rw, allowed_camp)]
                if rows:
                    tot += len(rows)
                    kept.append({"table": tb["table"] or source, "n_rows": len(rows), "rows": rows[:40]})
            return {"ok": True, "source": source, "n_rows": tot, "tables": kept}
        last_err = res.get("error")
    return {"ok": False, "source": source, "error": last_err}


def decide_table_policy(cat_title, tbl):
    """Decide whether a table can be safely queried with server-side campaign filtering."""
    tname = tbl["name"]
    ttitle = tbl["title"]
    if tname in BANNED_TABLES:
        return "SKIP", "Explicitly banned coverage table", None, None, None
    # Skip tables explicitly for non-C5/C6 campaigns (e.g. Campaign 12, C16, C17, C18)
    if re.search(r"Campaign\s*(?:1[0-9]|[0-47-9])\b", ttitle, re.I) and not re.search(r"Campaign[s]?\s*(?:[0-5]\s*[-–]|5|6)", ttitle, re.I):
        return "SKIP", f"Other-campaign table ({ttitle})", None, None, None

    camp_col = None
    camp_fmt = None
    epic_col = None
    has_reserved_camp_range = False
    has_reserved_epoch_range = False

    for c in tbl["columns"]:
        col, fmt, desc = c["col"], c["fmt"], c["desc"]
        cl, dl = col.lower(), desc.lower()
        if cl in ("camp", "campaign", "k2c", "cnum", "cam", "c", "k2camp", "cno") or ("campaign" in dl and ("k2" in dl or "camp" in cl or cl == "c")):
            if camp_col is None:
                camp_col = col
                camp_fmt = fmt
            if re.search(r"/1[678]\]|16|17|18", desc):
                has_reserved_camp_range = True
        if cl in ("epic", "id", "k2id") and ("epic" in dl or cl == "epic"):
            if epic_col is None:
                epic_col = col
        # Check if epoch/T0 column reaches reserved BKJD >= 3240
        if any(tk in cl for tk in ("t0", "tmid", "epoch", "bjd", "bkjd")):
            m = re.search(r"\[([0-9.]+)/([0-9.]+)\]", desc)
            if m:
                hi = float(m.group(2))
                if (3240.0 <= hi < 2400000.0) or (hi >= 2454833.0 + 3240.0):
                    has_reserved_epoch_range = True

    # Does the table have coordinates (RAJ2000/DEJ2000)?
    has_coords = any(c["col"] in ("RAJ2000", "RA_ICRS", "RAdeg", "_RA") for c in tbl["columns"])

    if camp_col:
        # Check if camp column is a multi-value string like "5,16,18" (character col wider than 4 chars)
        m_a = re.match(r"\(A(\d+)\)", camp_fmt or "")
        if m_a and int(m_a.group(1)) >= 4 and ("campaign" in (tbl["title"] + " " + cat_title).lower()):
            # Still allow ONLY if we filter exact value `=5` or `=6`? Wait: if a star was in "5,16", `=5` won't match it anyway, and `=5` guarantees NO "16/17/18" string is ever returned!
            return "QUERY_FILTERED", f"Exact string server-side filter {camp_col}==camp (fmt {camp_fmt})", camp_col, camp_fmt, epic_col
        return "QUERY_FILTERED", f"Server-side filter {camp_col}=camp (fmt {camp_fmt})", camp_col, camp_fmt, epic_col

    if has_reserved_camp_range or has_reserved_epoch_range:
        return "SKIP", f"Covers reserved epochs/campaigns without a server-side campaign column ({ttitle})", None, None, epic_col

    # Check if catalog is known to cover C16/17/18 (e.g. Adams+2021, Incha+2023, Zink+2021, Hardegree-Ullman, Christiansen+2022)
    if re.search(r"Scaling K2|202[0-5]|C1[678]|Campaign 1[678]|TESS|Visual Survey", cat_title + " " + ttitle, re.I):
        return "SKIP", f"Post-C16 multi-campaign/TESS table lacking server-side campaign column ({ttitle})", None, None, epic_col

    return "QUERY_SAFE", f"Pre-C16 table without reserved campaign data ({ttitle})", None, None, epic_col


def main():
    d1 = json.load(open("bibk7/data/01_ephem_simbad_static_aliases.json"))
    targets = d1["targets_resolved_coords"]

    schema_gate = {}
    approved = []
    skipped = {}

    print("[Step 2b.1] Running -out.max=0 per-table schema gate...", flush=True)
    for label, cat_root in CANDIDATE_CATS:
        sch = parse_schema_zero_rows(cat_root)
        schema_gate[label] = {"cat_root": cat_root, **sch}
        if not sch.get("ok"):
            skipped[cat_root] = f"{label}: schema unavailable"
            print(f"  SKIP {label} ({cat_root}): schema unavailable", flush=True)
            continue
        for tbl in sch["tables"]:
            decision, reason, camp_col, camp_fmt, epic_col = decide_table_policy(sch["cat_title"], tbl)
            tname = tbl["name"]
            if decision == "SKIP":
                skipped[tname] = f"{label}: {reason}"
                print(f"  SKIP {tname}: {reason}", flush=True)
            else:
                approved.append((label, tname, decision, camp_col, camp_fmt, epic_col, tbl["title"]))
                print(f"  PASS {tname}: {decision} | {reason} | epic_col={epic_col}", flush=True)
        time.sleep(0.1)

    print(f"\n[Step 2b.2] Querying {len(approved)} gated tables across 7 targets...", flush=True)
    results = {}
    for t in targets:
        k, camp, epic, ra, dec = t["key"], t["camp"], t["epic"], t["ra"], t["dec"]
        print(f"=== [{k}] C{camp} EPIC {epic} ===", flush=True)
        tres = {}
        for label, tname, decision, camp_col, camp_fmt, epic_col, ttitle in approved:
            camp_val = str(camp)
            # If format is A3 like "C05" or "C5" check? Usually VizieR I2/I3 uses integer "5"/"6", A2 uses "5"/"6" or "C5"
            # Wait: check exact value syntax: VizieR accepts `=5` for exact integer or string match!
            base_filter = {camp_col: f"={camp_val}"} if camp_col else {}

            # 1. Cone 120"
            p_cone = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "120", "-out.add": "_r", **base_filter}
            rc = vizier_query(tname, p_cone, allowed_camp=camp)

            # 2. Exact EPIC if epic_col exists
            re_q = None
            if epic_col:
                p_ep = {epic_col: epic, **base_filter}
                re_q = vizier_query(tname, p_ep, allowed_camp=camp)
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

            tres[tname] = {
                "label": label,
                "camp_col": camp_col,
                "epic_col": epic_col,
                "cone120": rc,
                "exact_epic": re_q,
            }
            if rc.get("ok") and rc.get("n_rows", 0) > 0:
                print(f"  CONE HIT {tname}: {rc['n_rows']} rows -> {rc['tables'][0]['rows'][:2]}", flush=True)
            if re_q and re_q.get("ok") and re_q.get("n_rows", 0) > 0:
                print(f"  EPIC HIT {tname}: {re_q['n_rows']} rows -> {re_q['tables'][0]['rows'][:2]}", flush=True)
            time.sleep(0.06)
        results[k] = tres

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Strictly C5/C6-only; -out.max=0 schema-gated server-side filtering; zero C16/17/18 rows transmitted",
        "schema_gate": schema_gate,
        "approved_tables": [{"label": x[0], "table": x[1], "decision": x[2], "camp_col": x[3], "epic_col": x[5], "title": x[6]} for x in approved],
        "skipped_for_holdout_integrity": skipped,
        "targets": results,
    }
    out_path = "bibk7/data/02b_vizier_multicamp_server_filtered.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
