#!/usr/bin/env python3
"""Step 8: Final targeted static verifications:
  1. All comments in Zooniverse PHT discussion 2169555 (strictly sanitized, no dates/sectors/times).
  2. Exact CfA VizieR Note (5) for CKS X (J/AJ/163/179) SB2=[1/5] flag and value distribution.
  3. Foreman-Mackey+ 2016 (dfm/peerless) static candidate list ID check.
  4. Kolbl+ 2015 (J/AJ/149/18) spectroscopic secondary-light check on CfA VizieR (schema-verified).
"""
import json
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

OUT_DIR = Path("./bib992")
net_log = []


def http_get(url: str, label: str, headers: dict | None = None, timeout: int = 25) -> bytes | None:
    hdrs = {"User-Agent": "bib992-static-research/1.0 (mailto:bib992@example.org)"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read()
            net_log.append({"label": label, "url": url, "bytes": len(raw), "status": resp.status})
            return raw
    except Exception as e:
        net_log.append({"label": label, "url": url, "bytes": 0, "error": str(e)})
        return None


def redact_timing(text: str) -> str:
    s = re.sub(r"\b(?:19|20)\d{2}[-/]\d{1,2}[-/]\d{1,2}\b", "[REDACTED_DATE]", text)
    s = re.sub(r"\b(?:BJD|BKJD|HJD|JD|MJD|BTJD|TBJD)\s*[:=]?\s*[0-9.+/-]+\b", "[REDACTED_EPOCH]", s, flags=re.I)
    s = re.sub(r"\b(?:sector|quarter|day|days)\s*\d+(?:\.\d+)?\b", "[REDACTED_TIME]", s, flags=re.I)
    s = re.sub(r"\b[QS]\d{1,2}\b", "[REDACTED_QS]", s)
    s = re.sub(r"\b245\d{4}(?:\.\d+)?\b", "[REDACTED_JD]", s)
    return s


def check_pht_discussion() -> dict:
    headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    url = "https://talk.zooniverse.org/comments?discussion_id=2169555&page_size=50"
    raw = http_get(url, "zoo_pht_disc_2169555", headers=headers)
    if not raw:
        return {"status": "error"}
    data = json.loads(raw.decode("utf-8", errors="replace"))
    comments = data.get("comments", [])
    sanitized = []
    for c in comments:
        body = str(c.get("body", ""))
        low = body.lower()
        sanitized.append({
            "comment_id": c.get("id"),
            "mentions_kepler992_b": bool(re.search(r"kepler[-\s]?992\s*b\b", low)),
            "mentions_kepler992_c": bool(re.search(r"kepler[-\s]?992\s*c\b", low)),
            "mentions_1877_01": ("1877.01" in low),
            "mentions_1877_02": ("1877.02" in low),
            "mentions_outer_period": any(s in low for s in ("134.8", "67.4", "269.6")),
            "mentions_single_or_extra": any(w in low for w in ("single", "second", "extra", "additional", "outer", "another planet", "monotransit", "candidate c")),
            "body_redacted": redact_timing(body)[:300],
        })
    return {"status": "ok", "comment_count": len(comments), "comments": sanitized}


def check_cks10_sb2_definition() -> dict:
    out = {}
    # Find the exact Note (5) link in CfA VizieR page for J/AJ/163/179/table1
    raw = http_get("https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/163/179/table1", "vizier_cks10_html")
    if raw:
        txt = raw.decode("utf-8", errors="replace")
        links = re.findall(r'href="([^"]*(?:METAnot|ReadMe|notid)[^"]*)"', txt, re.I)
        out["discovered_note_links"] = links[:10]
        # Fetch the METAnot link for Note 5 if found
        for lk in links:
            if "notid=5" in lk or "ReadMe" in lk:
                full = urllib.parse.urljoin("https://vizier.cfa.harvard.edu/viz-bin/", lk.replace("&amp;", "&"))
                nraw = http_get(full, f"vizier_note_fetch_{lk[:30]}")
                if nraw:
                    ntxt = re.sub(r"<[^>]+>", " ", nraw.decode("utf-8", errors="replace"))
                    ntxt = re.sub(r"\s+", " ", ntxt).strip()
                    out[f"note_text_{lk[:30]}"] = ntxt[:1000]
    # Also check SB2 value distribution across J/AJ/163/179/table1 (just SB2 column!)
    dist_url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/163/179/table1&-out=SB2&-out.max=2000"
    draw = http_get(dist_url, "vizier_cks10_sb2_dist")
    if draw:
        lines = [ln.strip() for ln in draw.decode("utf-8", errors="replace").splitlines() if ln and not ln.startswith("#")]
        counts = {}
        for ln in lines[3:]:
            counts[ln] = counts.get(ln, 0) + 1
        out["sb2_value_counts"] = counts
    return out


def check_kolbl2015_reamatch() -> dict:
    """Verify schema of Kolbl+ 2015 (J/AJ/149/18 - ReaMatch SB2 search on CKS Keck-HIRES spectra)
    and query allowlisted static columns for KIC 10454632 / KOI 1877.
    """
    out = {}
    sraw = http_get("https://vizier.cfa.harvard.edu/viz-bin/votable?-out.max=0&-source=J/AJ/149/18", "schema_kolbl2015")
    if not sraw:
        return {"status": "not_found"}
    assert b"<TR>" not in sraw and b"<TD>" not in sraw
    root = ET.fromstring(sraw)
    tag_ns = root.tag.split("}")[0].strip("{") if "}" in root.tag else ""
    p = f"{{{tag_ns}}}" if tag_ns else ""
    tables = {}
    for tbl in root.iter(f"{p}TABLE"):
        tname = tbl.attrib.get("name")
        fields = [f.attrib.get("name") for f in tbl.findall(f"{p}FIELD")]
        tables[tname] = fields
    out["schemas"] = tables
    # Query any verified table with safe static columns (no RV/epoch/date/flux)
    for tname, fields in tables.items():
        safe_cols = [c for c in fields if c.lower() not in ("rv", "drv", "date", "mjd", "hjd", "bjd", "epoch") and "rv" not in c.lower() and "flux" not in c.lower()]
        if not safe_cols:
            continue
        params = [("-source", tname), ("-out.max", "20"), ("-out.form", "tab"), ("-c", "284.4302987+47.6417388"), ("-c.rs", "10")]
        for c in safe_cols:
            params.append(("-out", c))
        qraw = http_get(f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?{urllib.parse.urlencode(params)}", f"kolbl2015_{tname}")
        rows = []
        if qraw:
            lines = [ln for ln in qraw.decode("utf-8", errors="replace").splitlines() if ln and not ln.startswith("#")]
            if len(lines) >= 3:
                hdr = [h.strip() for h in lines[0].split("\t")]
                for ln in lines[3:]:
                    parts = [x.strip() for x in ln.split("\t")]
                    parts += [""] * max(0, len(hdr) - len(parts))
                    rows.append(dict(zip(hdr, parts)))
        out[tname] = rows
    return out


def check_dfm_peerless() -> dict:
    """Check Foreman-Mackey+ 2016 (dfm/peerless) static repo for KIC 10454632 / KOI 1877."""
    raw = http_get("https://api.github.com/repos/dfm/peerless/git/trees/master?recursive=1", "gh_dfm_peerless")
    if not raw:
        raw = http_get("https://api.github.com/repos/dfm/peerless/git/trees/main?recursive=1", "gh_dfm_peerless_main")
    if not raw:
        return {"status": "not_found"}
    tree = json.loads(raw.decode("utf-8", errors="replace")).get("tree", [])
    cand_files = [t["path"] for t in tree if t.get("path", "").endswith((".csv", ".txt", ".tex", ".dat")) and t.get("size", 0) < 300000]
    checked = {}
    for p in cand_files[:12]:
        fraw = http_get(f"https://raw.githubusercontent.com/dfm/peerless/master/{p}", f"dfm_peerless_{p}")
        if fraw:
            txt = fraw.decode("utf-8", errors="replace")
            checked[p] = {
                "bytes": len(fraw),
                "hit_10454632": bool(re.search(r"\b10454632\b", txt)),
                "hit_1877": bool(re.search(r"\b(?:KOI[- ]?0*1877|K01877|1877\.0)\b", txt)),
            }
    return {"status": "ok", "files_checked": checked}


def main():
    results = {
        "pht_discussion_2169555": check_pht_discussion(),
        "cks10_sb2_definition": check_cks10_sb2_definition(),
        "kolbl2015_reamatch": check_kolbl2015_reamatch(),
        "dfm_peerless": check_dfm_peerless(),
    }
    out_path = OUT_DIR / "step8_final_checks.json"
    out_path.write_text(json.dumps({"results": results, "network_log": net_log}, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes) | Network bytes: {sum(x['bytes'] for x in net_log)}")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
