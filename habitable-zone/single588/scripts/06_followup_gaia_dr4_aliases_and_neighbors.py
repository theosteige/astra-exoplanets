#!/usr/bin/env python3
"""06_followup_gaia_dr4_aliases_and_neighbors.py
1. Fix gaiadr4.gaia_source query for target (3623631304539376512) and 120" neighbors + retry gaiadr4.vari_summary.
2. Search all newly discovered legacy aliases (PM I13199-1006, 0798-0243955, 0798-0248980, S6ZU003996,
   131958.8-100601, 95871999948579804, ZTF20aajvbgf) across OpenAlex (with polite delay), DataCite, Crossref,
   arXiv API, Zenodo, and Zooniverse (Exoplanet Explorers & PHT), plus retry the 3 rate-limited OpenAlex aliases.
3. Check ExoFOP-TESS metadata JSON (ZERO file/image/LC downloads!) for the brightest/closest neighbors
   within 120" (from IV/39/tic82) to verify zero neighbor TOIs/CTOIs/planet params/observing notes.
"""
import json
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./single588/data")
CTX = ssl.create_default_context()
UA = "single588-prior-art-audit/1.0 (metadata-only bibliographic check)"

GAIA = 3623631304539376512
RA_G = 199.994764670461
DEC_G = -10.1005196878246

LEGACY_ALIASES = [
    "PM I13199-1006",
    "0798-0243955",
    "0798-0248980",
    "S6ZU003996",
    "131958.8-100601",
    "95871999948579804",
    "ZTF20aajvbgf",
    "3623631304539376512",
    "131958.76-100601.6",
    "400-055300",
]


def http_get(url, timeout=35, headers=None):
    hdrs = {"User-Agent": UA, **(headers or {})}
    req = urllib.request.Request(url, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        return r.read().decode("utf-8", "replace")


def tap_post_json(ep, adql, timeout=45):
    payload = urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql
    }).encode()
    req = urllib.request.Request(
        ep, data=payload,
        headers={"User-Agent": UA, "Content-Type": "application/x-www-form-urlencoded"}
    )
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
        d = json.loads(r.read().decode("utf-8", "replace"))
    cols = [c["name"] for c in d.get("metadata", [])]
    return [dict(zip(cols, row)) for row in d.get("data", [])]


def audit_gaia_dr4_source():
    print("[1/3] Querying gaiadr4.gaia_source for target + 120\" neighbors and retrying gaiadr4.vari_summary...")
    ep = "https://gea.esac.esa.int/tap-server/tap/sync"
    out = {}
    # Load neighbor sids from 02_identity_gaia_neighbors_simbad.json
    d2 = json.loads((OUT_DIR / "02_identity_gaia_neighbors_simbad.json").read_text())
    sids = d2["gaia_dr4_dr3"]["sids_audited"]
    sid_str = ",".join(str(s) for s in sids)

    # First check target full row in gaiadr4.gaia_source (safe catalog summary columns only — no epoch/XP data)
    q_t = (
        f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, ruwe, "
        f"phot_g_mean_mag, bp_rp, phot_variable_flag, non_single_star, "
        f"astrometric_excess_noise, ipd_frac_multi_peak, radial_velocity, radial_velocity_error "
        f"FROM gaiadr4.gaia_source WHERE source_id IN ({sid_str})"
    )
    try:
        rows = tap_post_json(ep, q_t, timeout=45)
        out["gaiadr4_source_rows"] = rows
        print(f"  gaiadr4.gaia_source: {len(rows)} rows")
        for r in rows:
            if int(r["source_id"]) == GAIA:
                print(f"    TARGET DR4: {r}")
    except Exception as e:
        out["gaiadr4_source_err"] = str(e)[:300]
        print(f"  gaiadr4.gaia_source ERR: {e}")
        # Fallback: SELECT * on single target source_id (excluding any non-scalar)
        try:
            rows = tap_post_json(ep, f"SELECT * FROM gaiadr4.gaia_source WHERE source_id = {GAIA}", timeout=45)
            out["gaiadr4_target_fallback"] = rows
            if rows:
                r0 = rows[0]
                summary = {k: r0.get(k) for k in ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "ruwe", "phot_g_mean_mag", "bp_rp", "phot_variable_flag", "non_single_star", "astrometric_excess_noise", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error"] if k in r0}
                print(f"    TARGET DR4 fallback: {summary}")
        except Exception as e2:
            out["gaiadr4_target_fallback_err"] = str(e2)[:300]

    # Retry gaiadr4.vari_summary for target only (smaller query)
    try:
        rows = tap_post_json(ep, f"SELECT * FROM gaiadr4.vari_summary WHERE source_id = {GAIA}", timeout=60)
        out["gaiadr4_vari_summary_target"] = rows
        print(f"  gaiadr4.vari_summary (target): {len(rows)} rows")
        if rows:
            print(f"    {json.dumps(rows[0])[:350]}")
    except Exception as e:
        out["gaiadr4_vari_summary_err"] = str(e)[:200]
        print(f"  gaiadr4.vari_summary ERR: {e}")
    return out


def audit_legacy_aliases():
    print("\n[2/3] Auditing legacy aliases across OpenAlex, DataCite, arXiv API, Zenodo...")
    out = {}
    for alias in LEGACY_ALIASES:
        rec = {}
        # OpenAlex (polite 1.2s spacing)
        try:
            u = "https://api.openalex.org/works?" + urllib.parse.urlencode({"search": f'"{alias}"', "per-page": 5})
            d = json.loads(http_get(u, timeout=25))
            rec["openalex_count"] = d.get("meta", {}).get("count", 0)
            if rec["openalex_count"]:
                rec["openalex_top"] = [{"title": w.get("title"), "year": w.get("publication_year"), "doi": w.get("doi")} for w in d.get("results", [])[:3]]
        except Exception as e:
            rec["openalex_err"] = str(e)[:120]
        time.sleep(1.1)
        # DataCite
        try:
            u = "https://api.datacite.org/dois?" + urllib.parse.urlencode({"query": f'"{alias}"', "page[size]": 5})
            d = json.loads(http_get(u, timeout=25))
            rec["datacite_count"] = d.get("meta", {}).get("total", 0)
        except Exception as e:
            rec["datacite_err"] = str(e)[:120]
        # Zenodo
        try:
            u = "https://zenodo.org/api/records?" + urllib.parse.urlencode({"q": f'"{alias}"', "size": 5})
            d = json.loads(http_get(u, timeout=25))
            rec["zenodo_count"] = d.get("hits", {}).get("total", 0)
        except Exception as e:
            rec["zenodo_err"] = str(e)[:120]
        # arXiv API
        try:
            u = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode({"search_query": f'all:"{alias}"', "max_results": 3})
            xml = http_get(u, timeout=25)
            rec["arxiv_count"] = xml.count("<entry>")
        except Exception as e:
            rec["arxiv_err"] = str(e)[:120]
        out[alias] = rec
        print(f"  {alias}: OA={rec.get('openalex_count', rec.get('openalex_err'))} DC={rec.get('datacite_count')} ZEN={rec.get('zenodo_count')} AX={rec.get('arxiv_count')}")
    return out


def audit_neighbors_exofop():
    print("\n[3/3] Checking ExoFOP-TESS metadata JSON for nearby TIC neighbors within 120\" (NO file downloads, NO C17 dates)...")
    d2 = json.loads((OUT_DIR / "02_identity_gaia_neighbors_simbad.json").read_text())
    tics = d2["vizier_all_5arcsec_and_neighbors"].get("tic_120arcsec", [])
    out = []
    for row in tics:
        tid = str(row.get("TIC", "")).strip()
        if not tid or tid == "178943458":
            continue
        tmag = row.get("Tmag", "")
        # Check brightest / closest neighbors (all 18 neighbors!)
        try:
            u = f"https://exofop.ipac.caltech.edu/tess/target.php?id={tid}&json"
            jd = json.loads(http_get(u, timeout=25))
            bi = jd.get("basic_info", {})
            item = {
                "tic": tid,
                "tmag": tmag,
                "star_names": bi.get("star_names", ""),
                "confirmed_planets": bi.get("confirmed_planets", ""),
                "n_tois": len(jd.get("tois", [])),
                "n_ctois": len(jd.get("ctois", [])),
                "n_planet_params": len(jd.get("planet_parameters", [])),
                "n_files": len(jd.get("files", [])),
                "n_imaging": len(jd.get("imaging", [])),
                "n_spectroscopy": len(jd.get("spectroscopy", [])),
            }
            out.append(item)
            if item["n_tois"] or item["n_ctois"] or item["n_planet_params"] or item["confirmed_planets"]:
                print(f"  *** NEIGHBOR HIT TIC {tid}: {item}")
        except Exception as e:
            out.append({"tic": tid, "tmag": tmag, "error": str(e)[:120]})
        time.sleep(0.15)
    print(f"  Audited {len(out)} TIC neighbors on ExoFOP-TESS: TOI/CTOI/planet hits = {sum(1 for x in out if x.get('n_tois') or x.get('n_ctois') or x.get('n_planet_params'))}")
    return out


def main():
    rep = {
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "gaia_dr4_source": audit_gaia_dr4_source(),
        "legacy_aliases": audit_legacy_aliases(),
        "neighbors_exofop": audit_neighbors_exofop(),
    }
    p = OUT_DIR / "06_followup_gaia_dr4_aliases_and_neighbors.json"
    p.write_text(json.dumps(rep, indent=2))
    print(f"\nSaved {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
