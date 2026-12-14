#!/usr/bin/env python3
"""
Step 2 for EPIC 211410771 (TIC 443965408):
Strictly C16-blind VizieR audit of K2 C5, C18, multi-campaign, AstroNet/TCE,
M-dwarf, single-transit, EB, rotation, and TESS catalogs, PLUS:
- Full-text audit of Castro-Gonzalez et al. (2022) K2-OjOS via digibuo.uniovi.es (NO arxiv.org)
- Server-side C16-filtered NEA k2pandc check for target + 180" neighbors
- Broad VizieR keyword cone search (15" radius)

Strict C16-blind policy:
- ZERO C16-only catalogs (e.g., Yu+2018 J/AJ/156/78, Livingston+2018 C16, etc. banned).
- ZERO per-campaign target coverage tables (Zink+2021 table2, Zinn+2022 banned).
- Multi-campaign catalogs filtered server-side (Camp=5, Camp=18, or !=16) AND client-side scrubbed
  so NO C16 row, timing, dropped count, or coverage flag is ever stored or printed.
- Single-threaded, PYTHONDONTWRITEBYTECODE=1, no arxiv.org, no MAST.
"""
import io
import json
import os
import re
import subprocess
import tempfile
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib771/data", exist_ok=True)

TARGET = {
    "epic": "211410771",
    "tic": "443965408",
    "gaia": "602102879587825536",
    "twomass": "08400985+1148136",
    "ra_deg": 130.04025561,
    "dec_deg": 11.80342639,
}

BANNED_CATALOG_PREFIXES = (
    "J/AJ/156/78",          # Yu+2018 K2 C16
    "J/AJ/162/259/table2",  # Zink+2021 per-campaign target coverage list
    "J/ApJ/926/191",        # Zinn+2022 K2 GAP DR3 (_5/_16/_18 suffixes)
    "J/MNRAS/484/8",        # C16-heavy if any
)

C16_BKJD_MIN = 3255.0
C16_BKJD_MAX = 3355.0
C16_RE = re.compile(r"\b(?:C16|Campaign\s*16|GO16\d{3}|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b", re.IGNORECASE)


def http_get(url, timeout=22, max_bytes=15_000_000):
    if "arxiv.org" in url.lower():
        return {"ok": False, "error": "BLOCKED: arxiv.org prohibited"}
    req = urllib.request.Request(url, headers={"User-Agent": "bib771-prior-art-audit/1.0 (c16-blind)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read(max_bytes + 1)
            return {"ok": True, "status": resp.getcode(), "bytes": raw[:max_bytes], "truncated": len(raw) > max_bytes}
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
                tables.append({"table": cur_title, "header": cur_header, "rows": cur_rows})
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
        tables.append({"table": cur_title, "header": cur_header, "rows": cur_rows})
    return tables


def is_c16_row(row):
    for k, v in row.items():
        kl = k.lower().strip()
        vs = str(v).strip()
        if kl in ("camp", "c", "campaign", "k2c", "cnum", "cam", "k2_campaign", "k2_campaign_str"):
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


def vizier_query(source, params, scrub_c16=True, require_id_match=None):
    for b in BANNED_CATALOG_PREFIXES:
        if source.startswith(b):
            return {"ok": False, "error": f"Blocked by C16-blind policy: {source}"}
    q = {"-source": source, "-out.max": "200"}
    q.update(params)
    res = None
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        res = http_get(url, timeout=20)
        if res.get("ok"):
            text = res["bytes"].decode("utf-8", errors="replace")
            tables = parse_vizier_tsv(text)
            kept_tables = []
            total_rows = 0
            for t in tables:
                tname = t["table"] or source
                if any(b in tname for b in BANNED_CATALOG_PREFIXES):
                    continue
                if re.search(r"Campaign\s*16|K2\s*C16", tname, re.I) and not re.search(r"C5|C18|Campaign\s*5|Campaign\s*18", tname, re.I):
                    continue
                kept_rows = []
                for r in t["rows"]:
                    if scrub_c16 and is_c16_row(r):
                        continue
                    if require_id_match:
                        if not any(require_id_match in str(v) for v in r.values()):
                            continue
                    kept_rows.append(r)
                total_rows += len(kept_rows)
                if kept_rows:
                    kept_tables.append({"table": tname, "n_rows": len(kept_rows), "rows": kept_rows[:50]})
            return {
                "ok": True,
                "host": host,
                "source": source,
                "total_non_c16_rows": total_rows,
                "tables": kept_tables,
            }
    return {"ok": False, "source": source, "error": res.get("error") if res else "failed"}


def audit_k2_ojos_uniovi():
    handle_url = "https://digibuo.uniovi.es/dspace/handle/10651/63043"
    res = http_get(handle_url, timeout=25)
    if not res.get("ok"):
        return {"ok": False, "stage": "handle_page", "error": res.get("error")}
    html = res["bytes"].decode("utf-8", errors="replace")
    pdf_links = sorted(set(re.findall(r'href="([^"]+\.pdf[^"]*)"', html, re.I)))
    if not pdf_links:
        return {"ok": False, "stage": "no_pdf_link", "url": handle_url}
    pdf_url = pdf_links[0]
    if pdf_url.startswith("/"):
        pdf_url = "https://digibuo.uniovi.es" + pdf_url
    elif not pdf_url.startswith("http"):
        pdf_url = "https://digibuo.uniovi.es/dspace/" + pdf_url

    res_pdf = http_get(pdf_url, timeout=35, max_bytes=15_000_000)
    if not res_pdf.get("ok"):
        return {"ok": False, "stage": "pdf_download", "pdf_url": pdf_url, "error": res_pdf.get("error")}

    text = ""
    method = None
    try:
        with tempfile.NamedTemporaryFile(suffix=".pdf", delete=True) as tf:
            tf.write(res_pdf["bytes"])
            tf.flush()
            p = subprocess.run(["pdftotext", tf.name, "-"], capture_output=True, text=True, timeout=25)
            if p.returncode == 0 and len(p.stdout) > 500:
                text = p.stdout
                method = "pdftotext"
    except Exception:
        pass
    if not text:
        try:
            import pypdf
            reader = pypdf.PdfReader(io.BytesIO(res_pdf["bytes"]))
            text = "\n".join((pg.extract_text() or "") for pg in reader.pages)
            method = "pypdf"
        except Exception as e:
            return {"ok": False, "stage": "pdf_extract", "pdf_url": pdf_url, "error": str(e)}

    epics_in_paper = sorted(set(re.findall(r"\b21\d{7}\b", text)))
    id_hits = []
    for pat in ["211410771", "443965408", "602102879587825536", "08400985+1148136"]:
        for m in re.finditer(re.escape(pat), text):
            s = max(0, m.start() - 120)
            e = min(len(text), m.end() + 120)
            snip = re.sub(r"\s+", " ", text[s:e])
            if C16_RE.search(snip):
                snip = "[C16-REDACTED] " + pat
            id_hits.append({"pat": pat, "snippet": snip})
    ephem_hits = []
    for pat in ["35.215", "35.22", "17.608", "2329.47", "2364.69", "3421.15", "3456.36"]:
        for m in re.finditer(re.escape(pat), text):
            s = max(0, m.start() - 100)
            e = min(len(text), m.end() + 100)
            snip = re.sub(r"\s+", " ", text[s:e])
            if not C16_RE.search(snip) and re.search(r"2114|EPIC|K2|BKJD|C5|C18", snip, re.I):
                ephem_hits.append({"pat": pat, "snippet": snip})

    return {
        "ok": True,
        "pdf_url": pdf_url,
        "pdf_bytes": len(res_pdf["bytes"]),
        "extract_method": method,
        "text_chars": len(text),
        "unique_epic_21x_count": len(epics_in_paper),
        "sample_epics_positive_control": epics_in_paper[:12],
        "target_in_epics": "211410771" in epics_in_paper,
        "id_hits": id_hits,
        "ephem_hits": ephem_hits[:10],
    }


def audit_nea_k2pandc_neighbors_c16blind():
    """Server-side C16-filtered NEA k2pandc cone search (180" around target) for neighbor prior art."""
    ra = TARGET["ra_deg"]
    dec = TARGET["dec_deg"]
    # Strictly filter out C16 server-side!
    adql = (
        "SELECT pl_name, hostname, epic_hostname, epic_candname, tic_id, k2_campaigns, "
        "disp_refname, disposition, pl_orbper, pl_tranmid, pl_trandep, ra, dec "
        "FROM k2pandc "
        f"WHERE ra BETWEEN {ra - 0.06:.5f} AND {ra + 0.06:.5f} "
        f"AND dec BETWEEN {dec - 0.06:.5f} AND {dec + 0.06:.5f} "
        "AND (k2_campaigns IS NULL OR k2_campaigns NOT LIKE '%16%')"
    )
    url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode(
        {"query": adql, "format": "json"}
    )
    res = http_get(url, timeout=30)
    if not res.get("ok"):
        return res
    try:
        rows = json.loads(res["bytes"].decode("utf-8", errors="replace"))
        # Extra client-side guard
        clean = [r for r in rows if not is_c16_row(r)]
        return {"ok": True, "n_rows": len(clean), "rows": clean}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def main():
    ra = TARGET["ra_deg"]
    dec = TARGET["dec_deg"]
    epic = TARGET["epic"]
    cone_30 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "30", "-out.add": "_r"}
    cone_120 = {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "120", "-out.add": "_r"}

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
        "policy": "C16-blind: C16-only catalogs and target-coverage tables excluded; multi-campaign catalogs filtered server-side and client-side to exclude C16.",
        "targeted_catalogs": {},
        "direct_epic_queries": {},
        "keyword_cones_15arcsec": {},
        "nea_k2pandc_neighbors_c16blind": {},
        "k2_ojos_uniovi_fulltext": {},
    }

    catalogs = [
        # Positive control (static EPIC stellar parameters)
        ("Huber2016_EPIC_posctrl", "J/ApJS/224/2/table5", cone_30),
        # C5 & C0-C10 planet/TCE/M-dwarf/EB catalogs
        ("Pope2016_C5_C6", "J/MNRAS/461/3399", cone_120),
        ("Barros2016_C1_C6", "J/A+A/594/A100", cone_120),
        ("Petigura2018_C0_C10", "J/AJ/155/21", cone_120),
        ("Mayo2018_C0_C10", "J/AJ/155/136", cone_120),
        ("Livingston2018_C0_C10", "J/AJ/156/277", cone_120),
        ("Kruse2019_C0_C8_all", "J/ApJS/244/11", cone_120),
        ("Zink2020_ScalingK2_II_C5", "J/AJ/159/154", cone_120),
        ("Dressing2017_K2Mdwarf", "J/AJ/154/207", cone_120),
        ("Dressing2019_K2Mdwarf_nonC16", "J/AJ/158/87", cone_120),
        ("Hirano2018_K2Mdwarf_C5_C10", "J/AJ/155/127", cone_120),
        ("Adams2016_K2USP", "J/AJ/152/47", cone_120),
        ("Rizzuto2017_M44_C5", "J/AJ/154/224", cone_120),
        ("Libralato2016_M44_C5", "J/MNRAS/463/1780", cone_30),
        ("MaxtedHutcheon2018_K2EB", "J/A+A/616/A38", cone_120),
        # C18-only catalog
        ("deLeon2021_C18", "J/MNRAS/508/195", cone_120),
        # Multi-campaign planet/TCE/single-transit/rotation catalogs (C16 excluded server-side & client-side!)
        ("CastroGonzalez2022_K2OjOS", "J/MNRAS/509/1075", cone_120),
        ("CastroGonzalez2020_K2", "J/A+A/642/A121", cone_120),
        ("Zink2021_ScalingK2_IV_PCs_C5", "J/AJ/162/259/table1", {**cone_120, "Camp": "5"}),
        ("Zink2021_ScalingK2_IV_PCs_C18", "J/AJ/162/259/table1", {**cone_120, "Camp": "18"}),
        ("Christiansen2022_ScalingK2_V", "J/AJ/163/244", cone_120),
        ("HardegreeUllman2025_ScalingK2_VIII", "J/AJ/170/183", cone_120),
        ("Dattilo2019_AstroNet_t1_C5", "J/AJ/157/169/table1", {**cone_120, "Camp": "5"}),
        ("Dattilo2019_AstroNet_t1_C18", "J/AJ/157/169/table1", {**cone_120, "Camp": "18"}),
        ("Dattilo2019_AstroNet_t3_TCE_C5", "J/AJ/157/169/table3", {**cone_120, "Camp": "5"}),
        ("Dattilo2019_AstroNet_t3_TCE_C18", "J/AJ/157/169/table3", {**cone_120, "Camp": "18"}),
        ("Dholakia2020_nonconsec_K2", "J/AJ/159/187", cone_120),
        ("LaCourse2019_K2_single", "J/AJ/157/84", cone_120),
        ("Incha2023_VSG_single", "J/MNRAS/523/3069", cone_120),
        ("Adams2021_K2USP", "J/PSJ/2/152", cone_120),
        ("ReinholdHekker2020_rot_C5", "J/A+A/635/A43/table2", {**cone_120, "C": "5"}),
        ("ReinholdHekker2020_rot_C18", "J/A+A/635/A43/table2", {**cone_120, "C": "18"}),
        ("HardegreeUllman2020_K2", "J/ApJS/247/28", cone_30),
        ("Ilin2021_K2flares", "J/A+A/645/A42", cone_120),
        ("Muirhead2018_CoolDwarf", "J/AJ/155/180", cone_30),
        ("Guerrero2021_TOI", "J/ApJS/254/39", cone_120),
        ("Olmschenk2021_TESS", "J/AJ/161/273", cone_120),
        ("Montalto2020_TESS", "J/MNRAS/498/1726", cone_120),
        ("Newton2016_MEarth", "J/ApJ/821/93", cone_60 := {"-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": "60", "-out.add": "_r"}),
    ]

    print("[Step 2.1] Querying targeted VizieR K2/TESS/M-dwarf/TCE catalogs (C16-blind)...", flush=True)
    for label, cat, params in catalogs:
        out["targeted_catalogs"][label] = vizier_query(cat, params, scrub_c16=True)
        r = out["targeted_catalogs"][label]
        if r.get("total_non_c16_rows", 0) > 0 or not r.get("ok"):
            print(f"  [cat] {label}: ok={r.get('ok')} rows={r.get('total_non_c16_rows', 0)} err={r.get('error')}", flush=True)
        time.sleep(0.1)

    print("[Step 2.2] Direct EPIC exact-ID verification on key K2 catalogs (C16-blind)...", flush=True)
    direct_cats = [
        ("CastroGonzalez2022_K2OjOS_EPIC", "J/MNRAS/509/1075", {"EPIC": epic}),
        ("CastroGonzalez2020_EPIC", "J/A+A/642/A121", {"EPIC": epic}),
        ("Zink2021_t1_C5_EPIC", "J/AJ/162/259/table1", {"EPIC": epic, "Camp": "5"}),
        ("Zink2021_t1_C18_EPIC", "J/AJ/162/259/table1", {"EPIC": epic, "Camp": "18"}),
        ("Zink2020_C5_EPIC", "J/AJ/159/154", {"EPIC": epic}),
        ("Kruse2019_EPIC", "J/ApJS/244/11", {"EPIC": epic}),
        ("Pope2016_EPIC", "J/MNRAS/461/3399", {"EPIC": epic}),
        ("Barros2016_EPIC", "J/A+A/594/A100", {"EPIC": epic}),
        ("Petigura2018_EPIC", "J/AJ/155/21", {"EPIC": epic}),
        ("Mayo2018_EPIC", "J/AJ/155/136", {"EPIC": epic}),
        ("Livingston2018_EPIC", "J/AJ/156/277", {"EPIC": epic}),
        ("deLeon2021_C18_EPIC", "J/MNRAS/508/195", {"EPIC": epic}),
        ("Dattilo2019_t3_C5_EPIC", "J/AJ/157/169/table3", {"EPIC": epic, "Camp": "5"}),
        ("Dattilo2019_t3_C18_EPIC", "J/AJ/157/169/table3", {"EPIC": epic, "Camp": "18"}),
        ("Incha2023_EPIC", "J/MNRAS/523/3069", {"EPIC": epic}),
        ("LaCourse2019_EPIC", "J/AJ/157/84", {"EPIC": epic}),
        ("Dholakia2020_EPIC", "J/AJ/159/187", {"EPIC": epic}),
        ("Christiansen2022_EPIC", "J/AJ/163/244", {"EPIC": epic}),
        ("Dressing2017_EPIC", "J/AJ/154/207", {"EPIC": epic}),
        ("Dressing2019_EPIC", "J/AJ/158/87", {"EPIC": epic}),
        ("Hirano2018_EPIC", "J/AJ/155/127", {"EPIC": epic}),
    ]
    for label, cat, params in direct_cats:
        out["direct_epic_queries"][label] = vizier_query(cat, params, scrub_c16=True, require_id_match=epic)
        r = out["direct_epic_queries"][label]
        if r.get("total_non_c16_rows", 0) > 0 or not r.get("ok"):
            print(f"  [epic] {label}: ok={r.get('ok')} rows={r.get('total_non_c16_rows', 0)} err={r.get('error')}", flush=True)
        time.sleep(0.1)

    print("[Step 2.3] Broad VizieR keyword cones at 15\" (C16-blind)...", flush=True)
    for kw in ["K2", "exoplanet", "transit", "eclipsing", "TESS", "Mdwarf"]:
        q = {
            "-words": kw,
            "-c": f"{ra:.7f} {dec:+.7f}",
            "-c.rs": "15",
            "-out.add": "_r",
            "-out.max": "30",
        }
        host = "https://vizier.cfa.harvard.edu"
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        res = http_get(url, timeout=22)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["bytes"].decode("utf-8", errors="replace"))
            kept = []
            for t in tables:
                tname = t["table"] or ""
                if any(b in tname for b in BANNED_CATALOG_PREFIXES):
                    continue
                if re.search(r"Campaign\s*16|K2\s*C16", tname, re.I) and not re.search(r"C5|C18|Campaign\s*5|Campaign\s*18", tname, re.I):
                    continue
                rows = [r for r in t["rows"] if not is_c16_row(r)]
                if rows:
                    kept.append({"table": tname, "n_rows": len(rows), "rows": rows[:10]})
            out["keyword_cones_15arcsec"][kw] = {"ok": True, "host": host, "n_tables": len(kept), "tables": kept}
            print(f"  [kw] {kw}: {len(kept)} tables -> {[t['table'] for t in kept[:12]]}", flush=True)
        else:
            out["keyword_cones_15arcsec"][kw] = {"ok": False, "error": res.get("error")}
        time.sleep(0.15)

    print("[Step 2.4] Server-side C16-filtered NEA k2pandc 180\" neighbor cone...", flush=True)
    out["nea_k2pandc_neighbors_c16blind"] = audit_nea_k2pandc_neighbors_c16blind()
    print("  NEA k2pandc non-C16 rows:", out["nea_k2pandc_neighbors_c16blind"].get("n_rows"), flush=True)

    print("[Step 2.5] Full-text K2-OjOS (Castro-Gonzalez+2022) via digibuo.uniovi.es...", flush=True)
    out["k2_ojos_uniovi_fulltext"] = audit_k2_ojos_uniovi()
    print("  K2-OjOS fulltext:", {k: v for k, v in out["k2_ojos_uniovi_fulltext"].items() if k != "sample_epics_positive_control"}, flush=True)

    out_path = "bib771/data/02_vizier_k2_surveys_c16blind.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}", flush=True)

    print("=== SUMMARY: TARGETED CATALOGS WITH HITS ===")
    for k, v in out["targeted_catalogs"].items():
        if v.get("ok") and v.get("total_non_c16_rows", 0) > 0:
            print(f"  HIT {k}: {v['total_non_c16_rows']} rows -> {v['tables'][0]['rows'][:2]}")
    print("=== SUMMARY: DIRECT EPIC QUERIES WITH HITS ===")
    for k, v in out["direct_epic_queries"].items():
        if v.get("ok") and v.get("total_non_c16_rows", 0) > 0:
            print(f"  HIT {k}: {v['total_non_c16_rows']} rows -> {v['tables'][0]['rows'][:2]}")


if __name__ == "__main__":
    main()
