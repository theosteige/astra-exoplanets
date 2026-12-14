#!/usr/bin/env python3
"""
Step 5b for EPIC 211410771 / LP 485-39 / TIC 443965408:
1. Complete SIMBAD TAP bibliography (all 9 target refs + all neighbor refs within 180")
   via working CfA SIMBAD TAP endpoint (strictly C16-blind: flags any C16 paper without specifics).
2. 120" neighbor EPIC census via Huber+2016 (J/ApJS/224/2/table5) and neighbor TIC/EPIC cross-check.
3. Exact C16-blind ephemeris cross-check linking PHT discussion 2293422 (Sector 45 day 15.6)
   to ExoMiner++ rejected TESS TCE 443965408-1-S1-46 and testing compatibility with the C5+C18
   35.21527764 d / BKJD 2329.472774 / ~380 ppm hypothesis.

Policy: C16-blind, NO arxiv.org, NO MAST, NO git CLI, single-threaded, PYTHONDONTWRITEBYTECODE=1.
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib771/data", exist_ok=True)

SIMBAD_EP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
C16_WARN_RE = re.compile(
    r"\b(?:C16|Campaign\s*16|GO16\d{3}|2018AJ\.\.\.\.156\.\.\.78Y|Yu\s+et\s+al\.\s*\(?2018)\b",
    re.IGNORECASE,
)


def tap_simbad(adql):
    req = urllib.request.Request(
        SIMBAD_EP,
        data=urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}).encode(),
        headers={"User-Agent": "bib771-prior-art-audit/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        d = json.loads(r.read().decode("utf-8", errors="replace"))
        cols = [c["name"] for c in d.get("metadata", [])]
        return [dict(zip(cols, row)) for row in d.get("data", [])]


def fetch_vizier_huber_120():
    params = {
        "-source": "J/ApJS/224/2/table5",
        "-c": "130.0402556 +11.8034264",
        "-c.rs": "120",
        "-out.add": "_r",
        "-out.max": "50",
    }
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "bib771-prior-art-audit/1.0"})
    with urllib.request.urlopen(req, timeout=25) as r:
        txt = r.read().decode("utf-8", errors="replace")
    lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]
    hdr = None
    rows = []
    for ln in lines:
        if hdr is None:
            hdr = [p.strip() for p in ln.split("\t")]
            continue
        if set(ln.replace("\t", "").strip()) <= {"-"}:
            continue
        parts = [p.strip() for p in ln.split("\t")]
        if not rows and hdr and hdr[0] == "_r":
            try:
                float(parts[0])
            except ValueError:
                continue
        rows.append(dict(zip(hdr, parts)))
    return rows


def compute_tess_vs_k2_ephemeris():
    # K2 C5+C18 hypothesis (STRICTLY NO C16 DATES!)
    p_k2 = 35.21527764
    t0_bkjd = 2329.472774
    t0_bjd = t0_bkjd + 2454833.0
    t0_btjd = t0_bjd - 2457000.0  # 162.472774

    # ExoMiner++ rejected TESS SPOC TCE 443965408-1-S1-46
    p_tess = 47.367866520
    t0_tess_btjd = 1499.003  # TESS Sector 7
    depth_tess_ppm = 6269.547
    dur_tess_hr = 1.488

    # Planet Hunters TESS discussion 2293422 (Subject 71602205, Sector 45)
    s45_init_btjd = 2525.502704056907
    pht_day_reported = 15.6
    pht_btjd_est = s45_init_btjd + pht_day_reported  # 2541.1027

    # Compare PHT S45 event to ExoMiner++ TCE 443965408-1-S1-46
    n_tess_cycles = (pht_btjd_est - t0_tess_btjd) / p_tess
    tce_transit2_btjd = t0_tess_btjd + 22 * p_tess
    tce_transit2_s45_day = tce_transit2_btjd - s45_init_btjd

    # Compare BOTH TESS events to K2 C5+C18 hypothesis
    k2_cycles_at_tce_t0 = (t0_tess_btjd - t0_btjd) / p_k2
    k2_cycles_at_pht_s45 = (pht_btjd_est - t0_btjd) / p_k2
    dt_tess_2transits = tce_transit2_btjd - t0_tess_btjd
    dt_over_pk2 = dt_tess_2transits / p_k2

    # Period ratio & simple alias check
    ratio_ptess_pk2 = p_tess / p_k2
    # Check all integer divisors of dt_tess_2transits (1042.093 d) near 35.215 d
    dt_divisors_near_35 = {f"dt/{n}": round(dt_tess_2transits / n, 6) for n in range(28, 32)}

    return {
        "k2_c5_c18_hypothesis": {
            "period_d": p_k2,
            "t0_bkjd": t0_bkjd,
            "t0_bjd_tdb": round(t0_bjd, 6),
            "t0_btjd": round(t0_btjd, 6),
            "depth_ppm": 380.0,
        },
        "exominer_rejected_tess_tce": {
            "uid": "443965408-1-S1-46",
            "period_d": p_tess,
            "t0_btjd": t0_tess_btjd,
            "transit2_n22_btjd": round(tce_transit2_btjd, 6),
            "transit2_s45_relative_day": round(tce_transit2_s45_day, 4),
            "depth_ppm": depth_tess_ppm,
            "duration_hr": dur_tess_hr,
            "n_transits_observed": 2,
            "exominer_plusplus_escore": 0.00704,
            "exominer_plusplus_label": "FP",
            "exominer_unk_score": 0.012,
        },
        "pht_discussion_2293422": {
            "subject_id": 71602205,
            "sector": 45,
            "initial_btjd": round(s45_init_btjd, 6),
            "reported_day": pht_day_reported,
            "estimated_btjd": round(pht_btjd_est, 4),
            "cycles_from_tess_tce_t0": round(n_tess_cycles, 5),
            "offset_from_tce_n22_min": round((pht_btjd_est - tce_transit2_btjd) * 1440.0, 2),
            "conclusion": "PHT Subject 71602205 (#possibletransit at 15.6 d in Sector 45) is transit #2 (N=22) of rejected TESS SPOC TCE 443965408-1-S1-46.",
        },
        "compatibility_with_k2_35p215d_hypothesis": {
            "ratio_p_tess_over_p_k2": round(ratio_ptess_pk2, 6),
            "k2_cycles_at_tess_tce_t0_btjd1499": round(k2_cycles_at_tce_t0, 5),
            "k2_phase_at_tess_tce_t0": round(k2_cycles_at_tce_t0 % 1.0, 5),
            "k2_cycles_at_pht_s45_btjd2541": round(k2_cycles_at_pht_s45, 5),
            "k2_phase_at_pht_s45": round(k2_cycles_at_pht_s45 % 1.0, 5),
            "dt_s7_to_s45_over_p_k2": round(dt_over_pk2, 5),
            "dt_s7_to_s45_divisors_near_35d": dt_divisors_near_35,
            "depth_ratio_tess_over_k2": round(depth_tess_ppm / 380.0, 2),
            "compatible": False,
            "reason": "Incompatible in period (47.368 d vs 35.215 d; S7-to-S45 baseline 1042.09 d = 29.592 * P_K2, non-integer), epoch/phase (phases 0.953 and 0.545), and depth (~6270 ppm vs ~380 ppm, 16.5x deeper).",
        },
    }


def main():
    t_bib = tap_simbad(
        """
        SELECT h.oidref, b.main_id, b.otype, r.bibcode, r.title
        FROM has_ref AS h
        JOIN basic AS b ON h.oidref = b.oid
        JOIN ref AS r ON h.oidbibref = r.oidbib
        WHERE h.oidref = 4002366
        """
    )
    for r in t_bib:
        flag = bool(C16_WARN_RE.search(f"{r.get('bibcode','')} {r.get('title','')}"))
        r["c16_prior_disclosure_flag"] = flag
        if flag:
            r["title"] = "[C16-PRIOR-DISCLOSURE-TITLE-REDACTED]"

    n_bib = tap_simbad(
        """
        SELECT h.oidref, b.main_id, b.otype, r.bibcode, r.title
        FROM has_ref AS h
        JOIN basic AS b ON h.oidref = b.oid
        JOIN ref AS r ON h.oidbibref = r.oidbib
        WHERE h.oidref IN (6471850, 17850827, 18639844, 23824526)
        """
    )
    for r in n_bib:
        flag = bool(C16_WARN_RE.search(f"{r.get('bibcode','')} {r.get('title','')}"))
        r["c16_prior_disclosure_flag"] = flag
        if flag:
            r["title"] = "[C16-PRIOR-DISCLOSURE-TITLE-REDACTED]"

    huber_nb = fetch_vizier_huber_120()
    ephem_cmp = compute_tess_vs_k2_ephemeris()

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C16-blind, no arxiv.org, no MAST, no light curves/flux/images/spectra/RV.",
        "simbad_target_bib_all9": {"n_rows": len(t_bib), "rows": t_bib},
        "simbad_neighbor_bib": {"n_rows": len(n_bib), "rows": n_bib},
        "huber2016_epic_neighbors_120arcsec": {"n_rows": len(huber_nb), "rows": huber_nb},
        "tess_vs_k2_ephemeris_analysis": ephem_cmp,
    }
    out_path = "bib771/data/05b_simbad_9refs_neighbors_ephem.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")

    print(f"=== SIMBAD TARGET BIBLIOGRAPHY ({len(t_bib)} refs) ===")
    for r in t_bib:
        print(f"  {r['bibcode']} c16={r['c16_prior_disclosure_flag']} | {r['title']}")
    print(f"=== SIMBAD NEIGHBOR BIBLIOGRAPHY ({len(n_bib)} refs) ===")
    for r in n_bib:
        print(f"  {r['main_id']} ({r['otype']}) {r['bibcode']} | {(r['title'] or '')[:95]}")
    print(f"=== HUBER+2016 EPIC 120\" NEIGHBORS ({len(huber_nb)} rows) ===")
    for r in huber_nb:
        print(f"  sep={r.get('_r')}\" EPIC={r.get('EPIC')} Teff={r.get('Teff')} Rad={r.get('Rad')} Dist={r.get('Dist')}")
    print("=== TESS vs K2 EPHEMERIS ANALYSIS ===")
    print(json.dumps(ephem_cmp, indent=2))


if __name__ == "__main__":
    main()
