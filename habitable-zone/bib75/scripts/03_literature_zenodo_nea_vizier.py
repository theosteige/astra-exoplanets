#!/usr/bin/env python3
"""
Streamlined, live-flushed audit of:
1. Exact ephemeris & alias separation math:
   - Ephemeris A: C5 BKJD 2318.29 (PH Talk) / 2318.31122, C16 3301.968, C18 3453.28,
     P ~ 75.665 d (n=13, 2) and aliases (37.8325, 25.222, 18.916, 151.312 d, etc.)
   - Dattilo+19 rejected C16 'J' TCE: T0=3281.110189 + P=20.852384170 -> 3301.962573 BKJD
   - Ephemeris B: BKJD 2308.50458 + 26.671524 d (and harmonics)
2. arXiv API search & extra arXiv full-text LaTeX/table source tarball scans
   (specifically multi-campaign K2 C5/C16/C18 & single-transit papers not in ./bib211,
   plus re-checking VSG/single-transit papers for 75.665/37.83/3301.96/3453.28).
3. Zenodo citizen-science, K2 C5/C16/C18, single-transit, Santoni, PHANTOM delta,
   and eumemic audit (safe catalog/text metadata only).
4. OpenAlex bibliographic index retry.

Strictly metadata/catalog/bibliography only; portable relative paths only.
"""

import gzip
import io
import json
import os
import re
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

OUT_PATH = os.path.join("bib75", "data", "03_ephemeris_arxiv_zenodo_openalex.json")
BKJD_OFFSET = 2454833.0

TARGET_PATTERNS = [
    "211904757",
    "175264879",
    "660995883467817472",
    "08403514+1847490",
    "084035.18+184748.0",
    "08405+1847",
    "544-046594",
    "m44-ch-46-id-008223",
    "ZTF18aafaztr",
]
TARGET_RE = re.compile("|".join(re.escape(p) for p in TARGET_PATTERNS), re.IGNORECASE)
NUM_RE = re.compile(
    r"(?:75\.6[567]\d*|37\.8[234]\d*|26\.67[12]\d*|2318\.29|2318\.31|3301\.96|3301\.97|3453\.2[789])"
)


def fetch(url, headers=None, max_bytes=20_000_000, timeout=20):
    hdrs = {"User-Agent": "bib75-novelty-audit/1.0"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            raw = r.read(max_bytes + 1)
            return r.status, raw[:max_bytes], len(raw) > max_bytes
    except urllib.error.HTTPError as e:
        return e.code, e.read()[:1000], False
    except Exception as e:
        return 0, str(e).encode("utf-8"), False


def compute_ephemeris_separation():
    c5_ph = 2318.29
    c5_ref = 2318.31122
    c16 = 3301.968
    c18 = 3453.28

    dt_5_16_ref = c16 - c5_ref
    dt_5_16_ph = c16 - c5_ph
    dt_16_18 = c18 - c16
    dt_5_18_ref = c18 - c5_ref

    ns = [0.0, 13.0, 15.0]
    ts = [c5_ref, c16, c18]
    n_bar = sum(ns) / len(ns)
    t_bar = sum(ts) / len(ts)
    p_ols = sum((n - n_bar) * (t - t_bar) for n, t in zip(ns, ts)) / sum((n - n_bar) ** 2 for n in ns)
    t0_ols = t_bar - p_ols * n_bar
    residuals_ols = [round(t - (t0_ols + n * p_ols), 6) for n, t in zip(ns, ts)]

    common_aliases = {
        "2P_c16_c18_only_fails_c5_by_0.5cy": round(dt_16_18, 6),
        "P_k1_n13_n2": round(p_ols, 6),
        "P_k2_half_n26_n4": round(p_ols / 2.0, 6),
        "P_k3_n39_n6": round(p_ols / 3.0, 6),
        "P_k4_n52_n8": round(p_ols / 4.0, 6),
        "P_k5_n65_n10": round(p_ols / 5.0, 6),
        "P_k6_n78_n12": round(p_ols / 6.0, 6),
    }

    # Dattilo+19 rejected 'J' TCE
    dat_t0 = 3281.110189
    dat_p = 20.852384170
    dat_c16_next = dat_t0 + dat_p
    dat_c16_diff_days = dat_c16_next - c16
    dat_c5_cycles = (c5_ref - dat_t0) / dat_p
    dat_c5_nearest = dat_t0 + round(dat_c5_cycles) * dat_p
    dat_c18_cycles = (c18 - dat_t0) / dat_p
    dat_c18_nearest = dat_t0 + round(dat_c18_cycles) * dat_p

    # Candidate B: BKJD 2308.50458 + 26.671524 d
    b_t0 = 2308.50458
    b_p = 26.671524
    b_vs_events = {}
    for name, ep in [
        ("C5_PH_2318.29", c5_ph),
        ("C5_ref_2318.31122", c5_ref),
        ("C16_3301.968", c16),
        ("C18_3453.28", c18),
        ("Dattilo_T0_3281.110", dat_t0),
        ("Dattilo_T1_3301.963", dat_c16_next),
    ]:
        k_float = (ep - b_t0) / b_p
        k_near = round(k_float)
        pred = b_t0 + k_near * b_p
        diff = ep - pred
        b_vs_events[name] = {
            "epoch_bkjd": round(ep, 6),
            "k_float": round(k_float, 5),
            "k_nearest": k_near,
            "b_predicted_bkjd": round(pred, 6),
            "offset_days": round(diff, 6),
            "offset_cycles": round(diff / b_p, 5),
        }

    return {
        "ephemeris_A_hypothesis": {
            "c5_ph_bkjd": c5_ph,
            "c5_ref_bkjd": c5_ref,
            "c16_bkjd": c16,
            "c18_bkjd": c18,
            "dt_c5_c16_ref_days": round(dt_5_16_ref, 6),
            "dt_c5_c16_ph_days": round(dt_5_16_ph, 6),
            "dt_c16_c18_days": round(dt_16_18, 6),
            "dt_c5_c18_ref_days": round(dt_5_18_ref, 6),
            "dt_5_16_over_13": round(dt_5_16_ref / 13.0, 6),
            "dt_16_18_over_2": round(dt_16_18 / 2.0, 6),
            "dt_5_18_over_15": round(dt_5_18_ref / 15.0, 6),
            "linear_ols_k1_T0_bkjd": round(t0_ols, 6),
            "linear_ols_k1_P_days": round(p_ols, 6),
            "linear_ols_k1_residuals_days": residuals_ols,
            "common_aliases_days": common_aliases,
            "bjd_tdb_epochs": {
                "c5_ph": round(c5_ph + BKJD_OFFSET, 5),
                "c5_ref": round(c5_ref + BKJD_OFFSET, 5),
                "c16": round(c16 + BKJD_OFFSET, 5),
                "c18": round(c18 + BKJD_OFFSET, 5),
            },
        },
        "dattilo19_rejected_tce": {
            "T0_bkjd": dat_t0,
            "P_days": dat_p,
            "Dur_hr": 1.587288497,
            "Rp_Rs": 0.043291531,
            "IP": 0.48185,
            "Label": "J",
            "Camp": 16,
            "T0_plus_P_bkjd": round(dat_c16_next, 6),
            "T0_plus_P_minus_c16_3301_968_days": round(dat_c16_diff_days, 6),
            "T0_plus_P_minus_c16_minutes": round(dat_c16_diff_days * 1440.0, 2),
            "nearest_to_c5_ref_bkjd": round(dat_c5_nearest, 6),
            "c5_ref_offset_days": round(c5_ref - dat_c5_nearest, 6),
            "nearest_to_c18_bkjd": round(dat_c18_nearest, 6),
            "c18_offset_days": round(c18 - dat_c18_nearest, 6),
        },
        "ephemeris_B_candidate": {
            "T0_bkjd": b_t0,
            "P_days": b_p,
            "period_ratio_A_over_B": round(p_ols / b_p, 6),
            "period_ratio_Ahalf_over_B": round((p_ols / 2.0) / b_p, 6),
            "c5_epochs_bkjd": [round(b_t0 + k * b_p, 5) for k in range(0, 4)],
            "c16_epochs_bkjd": [round(b_t0 + k * b_p, 5) for k in range(36, 39)],
            "c18_epochs_bkjd": [round(b_t0 + k * b_p, 5) for k in range(41, 44)],
            "vs_ephemeris_A_and_dattilo": b_vs_events,
        },
    }


def audit_arxiv_extra():
    api_results = {}
    api_queries = [
        'all:"211904757"',
        'all:"175264879"',
        'all:"660995883467817472"',
        'all:"GO16015"',
        'all:"GO18027"',
        'all:"K2" AND all:"Campaign 18" AND all:"planet"',
        'all:"K2" AND all:"Campaign 16" AND all:"Campaign 18"',
        'all:"K2" AND (all:"single transit" OR all:"monotransit" OR all:"duotransit")',
    ]
    ns = {"atom": "http://www.w3.org/2005/Atom"}
    for q in api_queries:
        url = f"https://export.arxiv.org/api/query?search_query={urllib.parse.quote(q)}&start=0&max_results=20&sortBy=submittedDate&sortOrder=descending"
        st, raw, _ = fetch(url, timeout=15)
        entries = []
        if st == 200:
            try:
                root = ET.fromstring(raw)
                for e in root.findall("atom:entry", ns):
                    aid_full = (e.findtext("atom:id", "", ns) or "").split("/abs/")[-1]
                    aid = re.sub(r"v\d+$", "", aid_full)
                    title = re.sub(r"\s+", " ", (e.findtext("atom:title", "", ns) or "")).strip()
                    pub = (e.findtext("atom:published", "", ns) or "")[:10]
                    entries.append({"id": aid, "published": pub, "title": title})
            except Exception as ex:
                entries = [{"parse_error": str(ex)}]
        api_results[q] = {"status": st, "count": len(entries), "entries": entries[:10]}
        print(f"    arXiv API [{q[:45]}]: st={st} n={len(entries)}", flush=True)
        time.sleep(0.5)

    extra_papers = {
        "1912.04287": "Dholakia+2020 nonconsecutive K2 multi-campaign long-period planets",
        "1807.03152": "Mortier+2018 K2-263 b (cites GO16015)",
        "2104.06046": "de Leon+2021 K2 C18 / 37 planets",
        "1901.09092": "Livingston+2019 60 validated K2 planets",
        "1811.09612": "Hamann+2019 K2-146 C5/C16/C18",
        "1904.04980": "Sandford+2019 single-transit planets",
        "1905.07405": "Kawahara & Masuda 2019 long-period transiting planets",
        "1806.08757": "Giles+2018 K2 single transit",
        "1904.09313": "van Sluijs+2019 K2 single transit",
        "2003.06319": "Kovacs 2020 K2 transit search",
        "1903.00531": "Berardo+2019 HIP 41378 C5+C18",
        "1909.04625": "Santerne+2019 HIP 41378 C5+C18",
        "2302.00699": "Hirano+2023 K2-415",
        "2208.05981": "Valizadegan+2023 ExoMiner",
        "2302.07891": "Tarrants & Mendes 2023 K2 planets",
        "1901.00501": "Feinstein+2019 K2-288",
        "1807.08756": "Livingston+2018 K2-264 Praesepe M-dwarf",
        "1810.02350": "LaCourse+2019 K2 single transits (recheck 75.66/37.83/3301/3453)",
        "2305.13426": "Incha+2023 VSG K2 single transits (recheck 75.66/37.83/3301/3453)",
        "2204.07065": "Kristiansen+2022 VSG decade (recheck 75.66/37.83/3301/3453)",
    }
    tarball_results = {}
    for aid, desc in extra_papers.items():
        url = f"https://arxiv.org/e-print/{aid}"
        st, raw, trunc = fetch(url, max_bytes=20_000_000, timeout=20)
        if st != 200 or trunc:
            tarball_results[aid] = {"desc": desc, "status": st, "truncated": trunc}
            print(f"    arXiv e-print {aid}: st={st} trunc={trunc}", flush=True)
            time.sleep(0.4)
            continue
        files_scanned = 0
        id_hits = []
        num_hits = []

        def scan_blob(name, data_bytes):
            nonlocal files_scanned
            if not re.search(r"\.(?:tex|txt|csv|tsv|dat|tab|bbl|bib|md|sty)$", name, re.IGNORECASE):
                return
            files_scanned += 1
            txt = data_bytes.decode("utf-8", errors="replace")
            for m in TARGET_RE.finditer(txt):
                s, e = max(0, m.start() - 120), min(len(txt), m.end() + 120)
                id_hits.append({"file": name, "match": m.group(0), "snippet": txt[s:e].replace("\n", " ")})
            for m in NUM_RE.finditer(txt):
                s, e = max(0, m.start() - 100), min(len(txt), m.end() + 100)
                snip = txt[s:e].replace("\n", " ")
                if re.search(r"2119|17526|C16|C18|BKJD|EPIC", snip, re.IGNORECASE):
                    num_hits.append({"file": name, "match": m.group(0), "snippet": snip})

        try:
            with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
                for member in tf.getmembers():
                    if member.isfile() and member.size < 5_000_000:
                        f = tf.extractfile(member)
                        if f:
                            scan_blob(member.name, f.read())
        except Exception:
            try:
                scan_blob(f"{aid}.tex", gzip.decompress(raw))
            except Exception:
                scan_blob(f"{aid}.tex", raw)

        tarball_results[aid] = {
            "desc": desc,
            "status": st,
            "files_scanned": files_scanned,
            "id_hits": id_hits[:20],
            "num_hits": num_hits[:10],
        }
        print(f"    arXiv e-print {aid}: files={files_scanned} id_hits={len(id_hits)} num_hits={len(num_hits)}", flush=True)
        time.sleep(0.4)

    return {"api_queries": api_results, "tarball_scans": tarball_results}


def audit_zenodo_citizen_science():
    queries = [
        '"211904757"',
        '"175264879"',
        '"660995883467817472"',
        '"K2" "Campaign 18" planet',
        '"K2" "C5" "C16" "C18"',
        '"K2" "single transit"',
        '"K2" "monotransit"',
        '"K2" "duotransit"',
        '"Planet Hunters" "K2"',
        '"Visual Survey Group" "K2"',
        '"eumemic"',
        '"PHANTOM Candidate"',
        '"Giorgio Santoni" K2',
    ]
    out = {}
    records_to_inspect = {}
    for q in queries:
        url = f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=20&sort=mostrecent"
        st, raw, _ = fetch(url, timeout=20)
        if st == 200:
            try:
                d = json.loads(raw.decode("utf-8", errors="replace"))
                hits = d.get("hits", {}).get("hits", [])
                items = []
                for h in hits:
                    meta = h.get("metadata", {})
                    rec_id = str(h.get("id"))
                    title = meta.get("title", "")
                    desc = re.sub(r"<[^>]+>", " ", meta.get("description", ""))
                    pub = meta.get("publication_date", "")
                    doi = h.get("doi", "")
                    files = [{"key": f.get("key"), "size": f.get("size", 0)} for f in h.get("files", [])]
                    id_m = bool(TARGET_RE.search(title + " " + desc + " " + " ".join(f["key"] or "" for f in files)))
                    items.append({
                        "id": rec_id,
                        "doi": doi,
                        "date": pub,
                        "title": title[:160],
                        "id_match_in_meta": id_m,
                        "n_files": len(files),
                    })
                    if re.search(r"K2|exoplanet|transit|planet candidate|PHANTOM|Santoni|Visual Survey|Planet Hunters|eumemic", title, re.IGNORECASE) or q == '"eumemic"':
                        if rec_id not in records_to_inspect and len(records_to_inspect) < 16:
                            records_to_inspect[rec_id] = {"title": title, "doi": doi, "date": pub, "files": h.get("files", [])}
                out[q] = {"total": d.get("hits", {}).get("total", 0), "items": items[:12]}
                print(f"    Zenodo [{q}]: total={out[q]['total']} meta_hits={sum(1 for i in items if i['id_match_in_meta'])}", flush=True)
            except Exception as e:
                out[q] = {"status": st, "err": str(e)}
        else:
            out[q] = {"status": st}
        time.sleep(0.35)

    safe_file_scans = {}
    forbidden_re = re.compile(
        r"lightcurve|light_curve|_lc|flux|pixel|image|figure|plot|spec|rv|epoch|transit_time|ttv|"
        r"\.(?:png|jpg|pdf|fits|npy|npz|h5|mp4|zip|tar|gz)$",
        re.IGNORECASE,
    )
    for rec_id, rec in records_to_inspect.items():
        scans = []
        safe_f = [
            f for f in rec["files"]
            if f.get("links", {}).get("self")
            and f.get("size", 0) <= 2_000_000
            and not forbidden_re.search(f.get("key", ""))
            and re.search(r"\.(?:csv|tsv|txt|md|json|dat|tab)$", f.get("key", ""), re.IGNORECASE)
        ]
        for f in safe_f[:8]:
            key = f.get("key", "")
            link = f.get("links", {}).get("self", "")
            st, raw, _ = fetch(link, max_bytes=2_000_000, timeout=12)
            if st == 200:
                txt = raw.decode("utf-8", errors="replace")
                id_h = [m.group(0) for m in TARGET_RE.finditer(txt)]
                scans.append({"file": key, "bytes": len(raw), "id_hits": id_h[:20]})
            time.sleep(0.2)
        print(f"    Zenodo files {rec_id} ({rec['title'][:55]}): scanned={len(scans)} hits={sum(len(s['id_hits']) for s in scans)}", flush=True)
        safe_file_scans[rec_id] = {"title": rec["title"][:140], "doi": rec["doi"], "date": rec["date"], "scanned": scans}
    return {"queries": out, "safe_file_scans": safe_file_scans}


def retry_openalex():
    queries = ['"211904757"', '"175264879"', '"660995883467817472"', '"GO16015"', '"GO18027"', '"PM I08405+1847"', '"K2-OjOS"']
    out = {}
    for q in queries:
        url = f"https://api.openalex.org/works?search={urllib.parse.quote(q)}&per-page=10"
        st, raw, _ = fetch(url, timeout=15)
        if st == 200:
            try:
                d = json.loads(raw.decode("utf-8", errors="replace"))
                out[q] = {
                    "count": d.get("meta", {}).get("count", 0),
                    "items": [
                        {"year": w.get("publication_year"), "doi": w.get("doi"), "title": (w.get("title") or "")[:160]}
                        for w in d.get("results", [])[:5]
                    ],
                }
            except Exception as e:
                out[q] = {"status": st, "err": str(e)}
        else:
            out[q] = {"status": st}
        print(f"    OpenAlex [{q}]: {out[q].get('count', out[q].get('status'))}", flush=True)
        time.sleep(0.4)
    return out


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    report = {"generated_utc": datetime.now(timezone.utc).isoformat()}
    print("1/4 Computing exact ephemeris & alias separation...", flush=True)
    report["ephemeris_analysis"] = compute_ephemeris_separation()
    print("2/4 Auditing arXiv API & extra full-text tarballs...", flush=True)
    report["arxiv"] = audit_arxiv_extra()
    print("3/4 Auditing Zenodo citizen-science & K2 catalogs...", flush=True)
    report["zenodo"] = audit_zenodo_citizen_science()
    print("4/4 Retrying OpenAlex bibliographic index...", flush=True)
    report["openalex"] = retry_openalex()
    with open(OUT_PATH, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Wrote {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
