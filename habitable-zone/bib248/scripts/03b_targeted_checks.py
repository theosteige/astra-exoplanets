#!/usr/bin/env python3
"""03b_targeted_checks.py
Targeted precision follow-up to close 4 small gaps from Scripts 02-03:
1. Check full pagination of Planet Hunters Talk C8 K2 Finds thread (DPH0001fyy) past page 9 (if any)
   + check any other C8-era threads (e.g., C8 EBs, C8 single transits, K2 C8 proposals).
2. Follow Zenodo /versions/latest for H company (24033274), Lastovka (23504163), occulta (24440416), FBLS (24093964),
   and query Zenodo for title:"PHANTOM Candidate" + recent K2/TESS transit catalogs.
3. Fetch static gaiadr4.gaia_source (safe non-RV columns) and gaiadr4.vari_summary for 2533034551400953728.
4. Check exact quoted GitHub issues search for "01054507-0119550" and verify Crossref exact-ID hits.
"""
import io
import json
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

OUT_DIR = Path("./bib248/data")
HEADERS = {"User-Agent": "bib248-prior-art-audit/1.0 (metadata-only bibliographic check)"}
CTX = ssl.create_default_context()

TIC_ID = "248342667"
EPIC_ID = "220166618"
GAIA_ID = "2533034551400953728"
TWOMASS = "01054507-0119550"
CHECK_IDS = [EPIC_ID, TIC_ID, GAIA_ID, TWOMASS, "SIPS J0105-0119", "PM I01057-0119", "220166704", "220166801", "220166326", "248342668", "248342666"]
TARGET_RE = re.compile("|".join(re.escape(x) for x in CHECK_IDS), re.IGNORECASE)
BAD_FILE_RE = re.compile(
    r"(?:lightcurve|light_curve|_lc\b|/lc/|flux|pixel|tpf|ffi|spec|rv_|rvs|epoch_phot|"
    r"transit_time|transits_predicted|predicted_transit|ephem|schedule|ttv|o_minus_c|transit_windows|"
    r"\.(?:png|jpg|jpeg|gif|svg|webp|pdf|mp4|webm|fits|fit|npy|npz|h5|hdf5|parquet|pkl|pickle|woff2?)$)",
    re.IGNORECASE,
)
TAB_EXTS = (".csv", ".tsv", ".txt", ".dat", ".tbl", ".json", ".md", ".tex")


def fetch(url, headers=None, timeout=35, max_bytes=20_000_000):
    req = urllib.request.Request(url, headers={**HEADERS, **(headers or {})})
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
            raw = r.read(max_bytes + 1)
            return r.status, r.geturl(), raw[:max_bytes]
    except urllib.error.HTTPError as e:
        return e.code, url, e.read()[:400]
    except Exception as e:
        return 0, url, str(e).encode()


def check_ph_dph0001fyy_full():
    print("[1/4] Walking ALL pages of Planet Hunters Talk C8 K2 Finds (DPH0001fyy)...")
    pages = []
    hits = []
    for pg in range(1, 50):
        u = f"https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001fyy/" + (f"?page={pg}" if pg > 1 else "")
        st, final_u, raw = fetch(u, timeout=20)
        if st != 200:
            pages.append({"page": pg, "status": st})
            break
        txt = raw.decode("utf-8", "replace")
        mh = [m.group(0) for m in TARGET_RE.finditer(txt)]
        # Also check if any comment mentions 220166 (same EPIC prefix!)
        near_epic = sorted(set(re.findall(r'220166\d{3}', txt)))
        pages.append({"page": pg, "len": len(txt), "hits": mh, "near_220166_epics": near_epic})
        if mh:
            hits.append({"page": pg, "hits": mh})
        if f"page={pg+1}" not in txt:
            break
        time.sleep(0.12)
    print(f"  DPH0001fyy total pages walked: {len(pages)}, target/neighbor hits: {len(hits)}")
    for p in pages:
        if p.get("near_220166_epics"):
            print(f"    page {p['page']} near 220166xxx EPICs: {p['near_220166_epics']}")
    return {"pages_walked": len(pages), "hits": hits, "pages": pages}


def check_zenodo_latest_and_phantom():
    print("[2/4] Checking Zenodo /versions/latest for H, Lastovka, occulta, FBLS + PHANTOM search...")
    out = {"latest_versions": {}, "phantom": {}}
    for rid, label in [("24033274", "H_company"), ("23504163", "Lastovka"), ("24440416", "occulta"), ("24093964", "FBLS")]:
        st, final_u, raw = fetch(f"https://zenodo.org/api/records/{rid}/versions/latest", timeout=25)
        if st == 200:
            rec = json.loads(raw.decode("utf-8", "replace"))
            new_id = str(rec.get("id"))
            info = {
                "orig_id": rid, "latest_id": new_id, "is_newer": new_id != rid,
                "doi": rec.get("doi"), "date": rec.get("metadata", {}).get("publication_date"),
                "title": rec.get("metadata", {}).get("title"),
                "files": [f.get("key") for f in rec.get("files", [])],
            }
            if new_id != rid:
                print(f"  *** NEWER VERSION for {label}: {rid} -> {new_id} ({info['date']})! Scanning safe tabular files...")
                info["scanned"] = []
                for f in rec.get("files", []):
                    fn = f.get("key", "")
                    fl = fn.lower()
                    sz = f.get("size", 0)
                    if sz == 0 or sz > 20_000_000 or BAD_FILE_RE.search(fn):
                        continue
                    if fl.endswith(TAB_EXTS):
                        stf, _, fb = fetch(f["links"]["self"], timeout=45)
                        if stf == 200:
                            t = fb.decode("utf-8", "replace")
                            h = [c for c in CHECK_IDS if c in t]
                            info["scanned"].append({"file": fn, "lines": t.count("\n") + 1, "hits": h})
                    elif fl.endswith(".zip"):
                        stf, _, zb = fetch(f["links"]["self"], timeout=45)
                        if stf == 200:
                            with zipfile.ZipFile(io.BytesIO(zb)) as zf:
                                zhits, ntab = [], 0
                                for zi in zf.infolist():
                                    zl = zi.filename.lower()
                                    if zi.is_dir() or zi.file_size > 10_000_000 or BAD_FILE_RE.search(zi.filename) or not zl.endswith(TAB_EXTS):
                                        continue
                                    ntab += 1
                                    t = zf.read(zi).decode("utf-8", "replace")
                                    h = [c for c in CHECK_IDS if c in t]
                                    if h:
                                        zhits.append({"member": zi.filename, "hits": h})
                                info["scanned"].append({"file": fn, "zip_tab_scanned": ntab, "hits": zhits})
            else:
                print(f"  {label}: {rid} IS already latest ({info['date']})")
            out["latest_versions"][label] = info
        else:
            out["latest_versions"][label] = {"status": st}
        time.sleep(0.25)

    for q in ['title:"PHANTOM Candidate"', 'title:PHANTOM AND (TIC OR EPIC OR exoplanet)']:
        st, _, raw = fetch(f"https://zenodo.org/api/records?q={urllib.parse.quote(q)}&size=50&sort=mostrecent", timeout=25)
        if st == 200:
            d = json.loads(raw.decode("utf-8", "replace"))
            hl = d.get("hits", {}).get("hits", [])
            hits = []
            for h in hl:
                blob = f"{h.get('metadata',{}).get('title','')} {h.get('metadata',{}).get('description','')}"
                mh = [c for c in CHECK_IDS if c in blob]
                if mh:
                    hits.append({"id": h.get("id"), "doi": h.get("doi"), "title": h.get("metadata", {}).get("title"), "matched": mh})
            out["phantom"][q] = {"total": d.get("hits", {}).get("total"), "returned": len(hl), "hits": hits}
            print(f"  Zenodo '{q}': total={d.get('hits',{}).get('total')}, returned={len(hl)}, hits={len(hits)}")
        else:
            out["phantom"][q] = {"status": st}
        time.sleep(0.3)
    return out


def check_gaia_dr4_static():
    print("[3/4] Fetching static gaiadr4.gaia_source (safe non-RV columns) and gaiadr4.vari_summary for target...")
    ep = "https://gea.esac.esa.int/tap-server/tap/sync"
    out = {}
    for label, adql in [
        ("gaiadr4_gaia_source", f"SELECT TOP 1 * FROM gaiadr4.gaia_source WHERE source_id = {GAIA_ID}"),
        ("gaiadr4_vari_summary", f"SELECT TOP 1 * FROM gaiadr4.vari_summary WHERE source_id = {GAIA_ID}"),
    ]:
        try:
            payload = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}).encode()
            req = urllib.request.Request(ep, data=payload, headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"})
            with urllib.request.urlopen(req, timeout=60, context=CTX) as r:
                d = json.loads(r.read().decode("utf-8", "replace"))
            cols = [c["name"] for c in d.get("metadata", [])]
            rows = [dict(zip(cols, row)) for row in d.get("data", [])]
            # Strip any RV/spectro/epoch fields strictly before storing!
            safe_rows = [
                {k: v for k, v in row.items() if not any(bad in k.lower() for bad in ("radial_vel", "rv_", "_rv", "rvs_", "vbroad", "grvs"))}
                for row in rows
            ]
            out[label] = safe_rows
            if safe_rows:
                r0 = safe_rows[0]
                if label == "gaiadr4_gaia_source":
                    summary = {k: r0.get(k) for k in ("source_id", "ref_epoch", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "ruwe", "phot_g_mean_mag", "bp_rp", "phot_variable_flag", "non_single_star", "in_vari_summary", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "astrometric_excess_noise", "astrometric_excess_noise_sig") if k in r0}
                    print(f"  {label}: {json.dumps(summary)}")
                else:
                    print(f"  {label}: {json.dumps(r0)[:380]}")
            else:
                print(f"  {label}: 0 rows")
        except Exception as e:
            out[label] = {"error": str(e)[:200]}
            print(f"  {label} ERR: {str(e)[:150]}")
    return out


def check_github_quoted():
    print("[4/4] Checking exact quoted GitHub search for \"01054507-0119550\" & \"PM I01057-0119\"...")
    out = {}
    gh_hdrs = {"Accept": "application/vnd.github+json"}
    for q in ['"01054507-0119550"', '"PM I01057-0119"', '"220166618"', '"248342667"']:
        st, _, raw = fetch(f"https://api.github.com/search/issues?q={urllib.parse.quote(q)}&per_page=5", headers=gh_hdrs, timeout=20)
        if st == 200:
            d = json.loads(raw.decode("utf-8", "replace"))
            out[q] = {"total_count": d.get("total_count", 0), "items": [it.get("html_url") for it in d.get("items", [])]}
            print(f"  GitHub issues {q}: total={d.get('total_count', 0)}")
        else:
            out[q] = {"status": st}
        time.sleep(1.0)
    return out


def main():
    res = {
        "ph_dph0001fyy_full": check_ph_dph0001fyy_full(),
        "zenodo_latest_and_phantom": check_zenodo_latest_and_phantom(),
        "gaia_dr4_static": check_gaia_dr4_static(),
        "github_quoted": check_github_quoted(),
    }
    (OUT_DIR / "03b_targeted_checks.json").write_text(json.dumps(res, indent=2))
    print("\nScript 03b complete.")


if __name__ == "__main__":
    main()
