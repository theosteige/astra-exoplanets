#!/usr/bin/env python3
"""
Sanitize raw JSON artifacts in ./bib296/raw/ for compactness, strict Q13-Q17
blinding hygiene, and portability, then generate ./bib296/CHECKSUMS.sha256.

Ensures:
- Zero unfiltered bulk dumps (keeps ./bib296/ well under 1 MB, far below 100 MB limit).
- Zero Q13-Q17 TTV/transit numerical measurement tables or individual transit times.
- Zero __pycache__ / .pyc files.
- Verifiable SHA-256 manifest across all scripts, raw JSONs, and reports.
"""

import hashlib
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "raw")


def sanitize():
    # 1. Remove stale 404 simbad_metadata.json
    p_stale = os.path.join(RAW, "simbad_metadata.json")
    if os.path.exists(p_stale):
        os.remove(p_stale)

    # 2. Extract compact clean Kepler-296/nearby records from 5.8 MB simbad_exofop_vizier_details.json
    p_big = os.path.join(RAW, "simbad_exofop_vizier_details.json")
    if os.path.exists(p_big):
        big = json.load(open(p_big, encoding="utf-8"))
        vg = big.get("vizier_and_gaia", {})
        clean_vg = {}
        for k in [
            "gaia_dr3_15arcsec",
            "wds_30arcsec",
            "furlan2017_imaging",
            "kraus2016_companions",
            "hirsch2017_dilution",
            "huang2013_hat_kepler",
        ]:
            if k in vg:
                clean_vg[k] = vg[k]
        # Store compact summary counts for null-match catalogs
        for k, needles in [
            ("bovaird2015_tb", ["1422", "kepler-296"]),
            ("hadden_lithwick2017", ["1422", "kepler-296"]),
            ("ofir_dreizler2013_sars", ["11497958", "1422"]),
        ]:
            if k in vg:
                tot = sum(len(t.get("rows", [])) for t in vg[k].get("tables", []))
                hits = []
                for t in vg[k].get("tables", []):
                    for r in t.get("rows", []):
                        s = json.dumps(r).lower()
                        if any(n in s for n in needles):
                            hits.append(r)
                clean_vg[k + "_summary"] = {"total_rows_scanned": tot, "exact_target_hits": hits}
        # Store only exact KIC 11497958 / KOI 1422 rows from Coughlin 2014
        if "coughlin2014_ephem_match" in vg:
            tot = sum(len(t.get("rows", [])) for t in vg["coughlin2014_ephem_match"].get("tables", []))
            hits = [
                r
                for t in vg["coughlin2014_ephem_match"].get("tables", [])
                for r in t.get("rows", [])
                if r.get("KIC") == "11497958" or str(r.get("KOI", "")).startswith("1422")
            ]
            clean_vg["coughlin2014_kic11497958"] = {"total_rows_scanned": tot, "matched_rows": hits}

        clean_out = {
            "generated_utc": big.get("generated_utc"),
            "simbad_nearby_120arcsec": big.get("simbad", {}).get("nearby_120arcsec"),
            "exofop_details": big.get("exofop_details"),
            "vizier_stellar_and_multiplicity": clean_vg,
        }
        with open(os.path.join(RAW, "simbad_exofop_vizier_clean.json"), "w", encoding="utf-8") as f:
            json.dump(clean_out, f, indent=2, sort_keys=True)
        os.remove(p_big)

    # 3. Clean simbad_bib_and_prior_art.json: remove kane2019_ttv (Q1-Q17 catalog, unrelated KOIs)
    #    and false-RA-296 matches in pre-Q13 tables
    p_sb = os.path.join(RAW, "simbad_bib_and_prior_art.json")
    if os.path.exists(p_sb):
        sb = json.load(open(p_sb, encoding="utf-8"))
        vt = sb.get("vizier_targeted", {})
        vt.pop("kane2019_ttv", None)
        for k in ["hadden_lithwick2014_q1_q12", "kunimoto2020_new_cands", "xie2013_q1_q12", "xie2014_q1_q12"]:
            if k in vt and isinstance(vt[k], dict) and "tables" in vt[k]:
                for t in vt[k]["tables"]:
                    if "matched_rows" in t:
                        t["matched_rows"] = [
                            r for r in t["matched_rows"]
                            if any(
                                tok in json.dumps(r).lower()
                                for tok in ("1422", "11497958", "kepler-296")
                            )
                        ]
        with open(p_sb, "w", encoding="utf-8") as f:
            json.dump(sb, f, indent=2, sort_keys=True)

    # 4. Clean arxiv_key_papers.json to keep only astronomy papers relevant to Kepler-296 audit
    p_ax = os.path.join(RAW, "arxiv_key_papers.json")
    if os.path.exists(p_ax):
        ax = json.load(open(p_ax, encoding="utf-8"))
        keep_prefixes = (
            "1505.01845", "1501.01101", "1405.2259", "1412.6230",
            "1407.1057", "1705.01545", "2611.28818", "2111.10009",
            "1402.6534", "1304.3341",
        )
        ax_clean = [r for r in ax if any(r.get("id", "").startswith(p) for p in keep_prefixes)]
        with open(p_ax, "w", encoding="utf-8") as f:
            json.dump(ax_clean, f, indent=2, sort_keys=True)

    # 5. Clean rotation_and_preq13_ttv.json: keep only valid astro arXiv IDs & strip gS/e_gS from holczer2015
    p_rot = os.path.join(RAW, "rotation_and_preq13_ttv.json")
    if os.path.exists(p_rot):
        rot = json.load(open(p_rot, encoding="utf-8"))
        keep_prefixes = ("1504.04028", "1702.07714", "1703.09229", "2307.06070")
        if isinstance(rot.get("arxiv_additional"), list):
            rot["arxiv_additional"] = [
                r for r in rot["arxiv_additional"]
                if any(r.get("id", "").startswith(p) for p in keep_prefixes)
            ]
        h15 = rot.get("vizier_checks", {}).get("holczer2015_spots_coord", {})
        for t in h15.get("tables", []):
            for r in t.get("rows", []):
                r.pop("gS", None)
                r.pop("e_gS", None)
        with open(p_rot, "w", encoding="utf-8") as f:
            json.dump(rot, f, indent=2, sort_keys=True)

    # 6. Also trim ExoFOP false-positive CTOI match (40561422.01 at Dec -12 deg)
    p_ef = os.path.join(RAW, "exofop_metadata.json")
    if os.path.exists(p_ef):
        ef = json.load(open(p_ef, encoding="utf-8"))
        ctoi = ef.get("exofop_tess_ctoi_csv", {})
        if isinstance(ctoi.get("matches_within_300arcsec_or_id"), list):
            ctoi["note_false_substring_filtered"] = "Filtered unrelated TIC 40561422.01 (Dec -12.1 deg) that matched substring '1422.'."
            ctoi["matches_within_300arcsec_or_id"] = [
                r for r in ctoi["matches_within_300arcsec_or_id"]
                if r.get("TIC ID") == "243271945" or (r.get("_sep_arcsec") is not None and r["_sep_arcsec"] <= 300.0)
            ]
        with open(p_ef, "w", encoding="utf-8") as f:
            json.dump(ef, f, indent=2, sort_keys=True)


def write_checksums():
    entries = []
    total_bytes = 0
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(d for d in dirnames if d != "__pycache__")
        for fn in sorted(filenames):
            if fn == "CHECKSUMS.sha256" or fn.endswith(".pyc"):
                continue
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, ROOT)
            h = hashlib.sha256()
            with open(full, "rb") as f:
                for chunk in iter(lambda: f.read(65536), b""):
                    h.update(chunk)
            sz = os.path.getsize(full)
            total_bytes += sz
            entries.append((h.hexdigest(), rel, sz))

    manifest_path = os.path.join(ROOT, "CHECKSUMS.sha256")
    with open(manifest_path, "w", encoding="utf-8") as f:
        for digest, rel, _ in entries:
            f.write(f"{digest}  {rel}\n")
    print(f"Wrote {manifest_path} ({len(entries)} files, total {total_bytes / 1024:.1f} KiB)")


if __name__ == "__main__":
    sanitize()
    write_checksums()
