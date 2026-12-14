#!/usr/bin/env python3
"""
Step 1 for EPIC 211410771 (TIC 443965408 / Gaia 602102879587825536 / 2MASS J08400985+1148136):
- C5 & C18 ephemeris arithmetic and period aliases (STRICTLY NO C16 projections!)
- SIMBAD TAP resolution: direct IDs, 180" cone, all aliases, hierarchy, full bibliography (target + neighbors)
- Static catalog cross-match aliases: TIC v8.2, AllWISE, 2MASS, UCAC4, SDSS
- Static Gaia DR3 & DR4 catalog audit (non-epoch, non-RV, non-spectra ONLY; target + 120" neighbors)
- AAVSO VSX live API + VizieR variable/EB catalogs (180"-300" cone)
- Strictly C16-blind scan of allowed local caches (bib187, bib211, bib75, refs/records/443965408, refs/gaia_fields/211410771)

Constraints: PYTHONDONTWRITEBYTECODE=1, single-threaded, no arxiv.org, no MAST, no C16 data/coverage/timings.
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib771/data", exist_ok=True)
os.makedirs("bib771/reports", exist_ok=True)

TARGET = {
    "epic": "211410771",
    "tic": "443965408",
    "gaia": "602102879587825536",
    "twomass": "2MASS J08400985+1148136",
    "twomass_short": "08400985+1148136",
    "apass": "APASS 41723581",
    "sdss_dr9": "1237670595477045332",
    "ucac4": "510-047878",
    "wise": "J084009.73+114812.8",
    "ra_j2017p5": 130.04025560726575,
    "dec_j2017p5": 11.80342639070736,
    "ra_j2000": 130.041076,
    "dec_j2000": 11.803795,
    "pmra_masyr": -162.0336,
    "pmdec_masyr": -72.4654,
    "period_d": 35.21527764,
    "epoch_bkjd": 2329.472774,
    "depth_ppm": 380.0,
}

BJD_OFFSET = 2454833.0
BTJD_OFFSET = 2457000.0
C16_TEXT_RE = re.compile(r"\b(?:C16|Campaign\s*16|GO16\d{3}|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b", re.IGNORECASE)


def scrub_c16_text(s):
    if not s:
        return s
    out_lines = []
    for line in str(s).splitlines():
        if C16_TEXT_RE.search(line):
            out_lines.append("[C16-REDACTED]")
            continue
        if re.search(r"\b3(?:2[6-9]\d|3[0-4]\d)\.\d+", line):
            out_lines.append("[C16-EPOCH-REDACTED]")
            continue
        out_lines.append(line)
    return "\n".join(out_lines)


def compute_ephemeris_and_aliases():
    p = TARGET["period_d"]
    t0 = TARGET["epoch_bkjd"]
    # Strictly C5 (n=0,1) and C18 (n=31,32) ONLY; ZERO C16 cycles computed!
    c5_cycles = [0, 1]
    c18_cycles = [31, 32]
    c5_bkjd = [round(t0 + n * p, 6) for n in c5_cycles]
    c18_bkjd = [round(t0 + n * p, 6) for n in c18_cycles]
    all_bkjd = c5_bkjd + c18_bkjd

    aliases = {}
    for k in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]:
        aliases[f"P/{k}"] = round(p / k, 8)
    for k in [2, 3, 4]:
        aliases[f"{k}P"] = round(p * k, 8)

    # Also compute C5-to-C18 baseline integer-divisor period aliases (around n=31 +/- 5)
    dt_31 = 31 * p  # 1091.67360684 d
    baseline_aliases = {f"dt31/{n}": round(dt_31 / n, 8) for n in range(26, 37)}

    # P/2 intermediate epochs in C5 and C18 only
    p_half = p / 2.0
    p_half_c5 = [round(t0 - p_half, 6), round(t0 + p_half, 6), round(t0 + 1.5 * p, 6)]
    p_half_c18 = [round(c18_bkjd[0] - p_half, 6), round(c18_bkjd[0] + p_half, 6), round(c18_bkjd[1] + p_half, 6)]

    return {
        "period_d": p,
        "epoch_bkjd": t0,
        "depth_ppm": TARGET["depth_ppm"],
        "c5_cycles": c5_cycles,
        "c18_cycles": c18_cycles,
        "c5_epochs_bkjd": c5_bkjd,
        "c18_epochs_bkjd": c18_bkjd,
        "c5_c18_epochs_bjd_tdb": [round(x + BJD_OFFSET, 6) for x in all_bkjd],
        "c5_c18_epochs_btjd": [round(x + BJD_OFFSET - BTJD_OFFSET, 6) for x in all_bkjd],
        "c5_c18_epochs_mjd": [round(x + BJD_OFFSET - 2400000.5, 6) for x in all_bkjd],
        "dt_c5_to_c18_n31_d": round(dt_31, 6),
        "period_aliases_d": aliases,
        "baseline_dt31_aliases_d": baseline_aliases,
        "p_half_c5_mid_bkjd": p_half_c5,
        "p_half_c18_mid_bkjd": p_half_c18,
        "policy_note": "C16 projections and timings strictly omitted to enforce C16 blindness.",
    }


def http_get_text(url, data=None, timeout=35, headers=None):
    if "arxiv.org" in url.lower():
        return {"ok": False, "error": "BLOCKED: arxiv.org prohibited"}
    req_headers = {"User-Agent": "bib771-prior-art-audit/1.0 (metadata-only; c16-blind)"}
    if headers:
        req_headers.update(headers)
    if data is not None:
        encoded = urllib.parse.urlencode(data).encode("utf-8")
        req = urllib.request.Request(url, data=encoded, headers=req_headers)
    else:
        req = urllib.request.Request(url, headers=req_headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return {"ok": True, "status": resp.getcode(), "text": resp.read().decode("utf-8", errors="replace")}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def tap_dict_rows(endpoints, adql, timeout=40):
    last = None
    for ep in endpoints:
        res = http_get_text(
            ep,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
            timeout=timeout,
        )
        if res.get("ok"):
            try:
                parsed = json.loads(res["text"])
                cols = [c["name"] for c in parsed.get("metadata", [])]
                rows = [dict(zip(cols, r)) for r in parsed.get("data", [])]
                return {"ok": True, "endpoint": ep, "status": res["status"], "n_rows": len(rows), "rows": rows}
            except Exception as e:
                last = {"ok": False, "endpoint": ep, "error": f"JSON parse error: {e}", "snippet": res["text"][:300]}
        else:
            last = {"ok": False, "endpoint": ep, "error": res.get("error")}
    return last or {"ok": False, "error": "no endpoints"}


def audit_simbad():
    eps = [
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
    ]
    ra = TARGET["ra_j2017p5"]
    dec = TARGET["dec_j2017p5"]
    out = {}

    id_terms = [
        "EPIC 211410771",
        "TIC 443965408",
        "Gaia DR3 602102879587825536",
        "Gaia DR2 602102879587825536",
        "2MASS J08400985+1148136",
        "UCAC4 510-047878",
    ]
    in_clause = ", ".join(f"'{t}'" for t in id_terms)
    out["direct_id_lookup"] = tap_dict_rows(
        eps,
        f"""
        SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec, b.plx_value, b.sp_type, b.nbref, i.id AS matched_id
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        WHERE i.id IN ({in_clause})
        """,
    )

    out["cone_180arcsec"] = tap_dict_rows(
        eps,
        f"""
        SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec, b.plx_value, b.sp_type, b.nbref,
               DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
        FROM basic AS b
        WHERE 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra}, {dec}, 0.05))
        ORDER BY sep_arcsec ASC
        """,
    )

    target_oids = set()
    neighbor_oids = set()
    if out["direct_id_lookup"].get("ok"):
        for r in out["direct_id_lookup"]["rows"]:
            target_oids.add(r["oid"])
    if out["cone_180arcsec"].get("ok"):
        for r in out["cone_180arcsec"]["rows"]:
            sep = r.get("sep_arcsec")
            if sep is not None and sep <= 15.0:
                target_oids.add(r["oid"])
            else:
                neighbor_oids.add(r["oid"])

    out["target_oids"] = sorted(target_oids)
    out["neighbor_oids"] = sorted(neighbor_oids)

    if target_oids:
        oid_list = ", ".join(str(x) for x in sorted(target_oids))
        out["target_idents"] = tap_dict_rows(
            eps, f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id"
        )
        out["target_hierarchy"] = tap_dict_rows(
            eps,
            f"""
            SELECT h.parent, bp.main_id AS parent_id, bp.otype AS parent_otype,
                   h.child, bc.main_id AS child_id, bc.otype AS child_otype
            FROM h_link AS h
            JOIN basic AS bp ON h.parent = bp.oid
            JOIN basic AS bc ON h.child = bc.oid
            WHERE h.parent IN ({oid_list}) OR h.child IN ({oid_list})
            """,
        )
        hier_oids = set(target_oids)
        if out["target_hierarchy"].get("ok"):
            for r in out["target_hierarchy"]["rows"]:
                hier_oids.add(r["parent"])
                hier_oids.add(r["child"])
        h_oid_list = ", ".join(str(x) for x in sorted(hier_oids))
        if hier_oids - target_oids:
            out["hierarchy_all_idents"] = tap_dict_rows(
                eps, f"SELECT oidref, id FROM ident WHERE oidref IN ({h_oid_list}) ORDER BY oidref, id"
            )
        out["target_bibliography"] = tap_dict_rows(
            eps,
            f"""
            SELECT h.oidref, b.main_id, b.otype, r.bibcode, r.year, r.journal, r.title
            FROM has_ref AS h
            JOIN basic AS b ON h.oidref = b.oid
            JOIN ref AS r ON h.oidbibref = r.oidbib
            WHERE h.oidref IN ({h_oid_list})
            ORDER BY r.year DESC, r.bibcode DESC
            """,
        )

    if neighbor_oids:
        n_list = ", ".join(str(x) for x in sorted(neighbor_oids))
        out["neighbor_idents"] = tap_dict_rows(
            eps, f"SELECT oidref, id FROM ident WHERE oidref IN ({n_list}) ORDER BY oidref, id"
        )
        out["neighbor_bibliography"] = tap_dict_rows(
            eps,
            f"""
            SELECT h.oidref, b.main_id, b.otype, r.bibcode, r.year, r.title
            FROM has_ref AS h
            JOIN basic AS b ON h.oidref = b.oid
            JOIN ref AS r ON h.oidbibref = r.oidbib
            WHERE h.oidref IN ({n_list})
            ORDER BY h.oidref, r.year DESC, r.bibcode DESC
            """,
        )

    return out


def audit_gaia_static():
    """Strictly static Gaia DR3 & DR4 tables ONLY. ZERO epoch photometry, ZERO spectra, ZERO RV columns."""
    eps = ["https://gea.esac.esa.int/tap-server/tap/sync"]
    gid = TARGET["gaia"]
    ra = TARGET["ra_j2017p5"]
    dec = TARGET["dec_j2017p5"]
    out = {"dr3": {}, "dr4": {}, "neighbors_120arcsec": {}}

    out["dr3"]["gaia_source"] = tap_dict_rows(
        eps,
        f"""
        SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
               phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
               ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
               phot_variable_flag, non_single_star, has_xp_continuous, in_qso_candidates, in_galaxy_candidates
        FROM gaiadr3.gaia_source
        WHERE source_id = {gid}
        """,
    )

    dr3_tables = [
        "gaiadr3.vari_summary",
        "gaiadr3.vari_classifier_result",
        "gaiadr3.vari_planetary_transit",
        "gaiadr3.vari_eclipsing_binary",
        "gaiadr3.vari_rotation_modulation",
        "gaiadr3.vari_short_timescale",
        "gaiadr3.nss_two_body_orbit",
        "gaiadr3.nss_acceleration_astro",
        "gaiadr3.nss_vim_fl",
    ]
    for tbl in dr3_tables:
        out["dr3"][tbl] = tap_dict_rows(eps, f"SELECT * FROM {tbl} WHERE source_id = {gid}")

    out["dr4"]["gaia_source"] = tap_dict_rows(
        eps,
        f"""
        SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
               phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
               ipd_frac_multi_peak, phot_variable_flag, non_single_star
        FROM gaiadr4.gaia_source
        WHERE source_id = {gid}
        """,
    )
    if not out["dr4"]["gaia_source"].get("ok"):
        out["dr4"]["gaia_source"] = tap_dict_rows(
            eps,
            f"""
            SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
                   phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
                   phot_variable_flag
            FROM gaiadr4.gaia_source
            WHERE source_id = {gid}
            """,
        )

    dr4_tables = [
        "gaiadr4.gaia_exoplanet_candidates",
        "gaiadr4.vari_planetary_transit",
        "gaiadr4.vari_eclipsing_binary",
        "gaiadr4.vari_classifier_result",
        "gaiadr4.vari_rotation_modulation",
        "gaiadr4.vari_short_timescale",
        "gaiadr4.vari_compact_companion",
        "gaiadr4.vari_flaring_star",
        "gaiadr4.nss_two_body_orbit",
        "gaiadr4.nss_two_body_orbit_supp",
        "gaiadr4.nss_acceleration_astro",
        "gaiadr4.nss_vim_fl",
        "gaiadr4.nss_multiplicity",
        "gaiadr4.nss_resolved_pair",
        "gaiadr4.nss_multiple_orbits",
        "gaiadr4.nss_masses",
        "gaiadr4.spurious_signal",
    ]
    for tbl in dr4_tables:
        out["dr4"][tbl] = tap_dict_rows(eps, f"SELECT * FROM {tbl} WHERE source_id = {gid}")

    # Neighbors within 120" in Gaia DR3
    out["neighbors_120arcsec"]["dr3_cone"] = tap_dict_rows(
        eps,
        f"""
        SELECT source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, phot_variable_flag, non_single_star,
               DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
        FROM gaiadr3.gaia_source
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.0333333))
        ORDER BY sep_arcsec ASC
        """,
    )

    n_ids = []
    if out["neighbors_120arcsec"]["dr3_cone"].get("ok"):
        for r in out["neighbors_120arcsec"]["dr3_cone"]["rows"]:
            n_ids.append(str(r["source_id"]))
    out["neighbors_120arcsec"]["neighbor_source_ids"] = n_ids

    if n_ids:
        in_ids = ", ".join(n_ids)
        for tbl in [
            "gaiadr3.vari_eclipsing_binary",
            "gaiadr3.vari_planetary_transit",
            "gaiadr3.vari_classifier_result",
            "gaiadr3.nss_two_body_orbit",
            "gaiadr4.gaia_exoplanet_candidates",
            "gaiadr4.vari_planetary_transit",
            "gaiadr4.vari_eclipsing_binary",
            "gaiadr4.vari_classifier_result",
            "gaiadr4.nss_two_body_orbit",
        ]:
            out["neighbors_120arcsec"][tbl] = tap_dict_rows(eps, f"SELECT * FROM {tbl} WHERE source_id IN ({in_ids})")

    return out


def vizier_tsv(source, ra, dec, radius_arcsec=180.0):
    params = {
        "-source": source,
        "-c": f"{ra:.7f} {dec:+.7f}",
        "-c.rs": str(radius_arcsec),
        "-out.max": "200",
        "-out.add": "_r",
    }
    res = None
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
        res = http_get_text(url, timeout=30)
        if res.get("ok"):
            break
    if not res or not res.get("ok"):
        return {"ok": False, "error": res.get("error") if res else "failed"}
    lines = [ln for ln in res["text"].splitlines() if ln.strip() and not ln.startswith("#")]
    rows = []
    header = None
    for ln in lines:
        if header is None:
            header = [p.strip() for p in ln.split("\t")]
            continue
        if set(ln.replace("\t", "").strip()) <= {"-"}:
            continue
        parts = [p.strip() for p in ln.split("\t")]
        if len(rows) == 0 and header and header[0] == "_r":
            try:
                float(parts[0])
            except ValueError:
                continue
        rows.append(dict(zip(header, parts)))
    return {"ok": True, "source": source, "n_rows": len(rows), "rows": rows[:50]}


def audit_vsx_variables_and_static_aliases():
    ra = TARGET["ra_j2017p5"]
    dec = TARGET["dec_j2017p5"]
    out = {"static_aliases": {}, "vizier_variable_eb": {}}

    # Static catalog cross-match (target + immediate neighbors)
    for label, cat, rad in [
        ("tic82_60arcsec", "IV/39/tic82", 60.0),
        ("allwise_15arcsec", "II/328/allwise", 15.0),
        ("twomass_15arcsec", "II/246/out", 15.0),
        ("ucac4_15arcsec", "I/322A/out", 15.0),
        ("sdss_dr12_15arcsec", "V/147/sdss12", 15.0),
    ]:
        out["static_aliases"][label] = vizier_tsv(cat, ra, dec, radius_arcsec=rad)
        time.sleep(0.15)

    # AAVSO VSX live JSON API (300" cone)
    vsx_url = f"https://www.aavso.org/vsx/index.php?view=api.list&ra={ra:.6f}&dec={dec:.6f}&radius=0.08333&format=json"
    res = http_get_text(vsx_url, timeout=30)
    if res.get("ok"):
        try:
            out["aavso_vsx_live_300arcsec"] = {"ok": True, "data": json.loads(res["text"])}
        except Exception as e:
            out["aavso_vsx_live_300arcsec"] = {"ok": False, "error": str(e), "snippet": res["text"][:400]}
    else:
        out["aavso_vsx_live_300arcsec"] = res

    var_catalogs = [
        ("B/vsx/vsx", 300.0),
        ("B/gcvs/gcvs_cat", 300.0),
        ("II/366/catv2021", 180.0),         # ASAS-SN variables
        ("J/ApJS/249/18/table2", 180.0),    # ZTF periodic variables (Chen+2020)
        ("J/AJ/156/241/table4", 180.0),     # ATLAS variables (Heinze+2018)
        ("J/ApJS/213/9/table3", 180.0),     # CRTS periodic variables
        ("J/A+A/705/A247", 180.0),          # Arevalo+2026 ZTF
        ("I/358/veb", 180.0),               # Gaia DR3 EBs
        ("J/ApJS/258/16/tess-ebs", 300.0),  # Prsa+2022 TESS EBs
        ("J/MNRAS/452/3561", 300.0),        # Kirk+2016 Kepler/K2 EBs
        ("J/A+A/579/A19", 300.0),           # Armstrong+2015 K2 variables
        ("J/MNRAS/456/2260", 300.0),        # Armstrong+2016 K2 variables
        ("J/ApJS/259/33/table1", 300.0),    # Kunimoto+2022 TESS faint star search
        ("J/AJ/165/267/table1", 60.0),      # Hardegree-Ullman+2023 binarity
        ("J/A+A/657/A7/tablea3", 60.0),     # Kervella+2022 CPM companions
        ("J/MNRAS/506/2269/table1", 60.0),  # El-Badry+2021 Gaia eDR3 wide binaries
    ]
    for cat, rad in var_catalogs:
        out["vizier_variable_eb"][cat] = vizier_tsv(cat, ra, dec, radius_arcsec=rad)
        time.sleep(0.15)

    return out


def scan_allowed_local_caches():
    """Strictly C16-blind scan of ONLY allowed static directories: bib187, bib211, bib75, refs/records/443965408, refs/gaia_fields/211410771."""
    patterns = [
        "211410771",
        "443965408",
        "602102879587825536",
        "08400985+1148136",
        "084009.73+114812.8",
        "510-047878",
        "41723581",
        "1237670595477045332",
        "35.215",
        "2329.47",
        "2364.69",
        "3421.15",
        "3456.36",
    ]
    results = {}

    # Safe files in bib211, bib75, bib187 (skip any C16 files!)
    safe_cache_files = [
        "bib211/data/ph_DPH00019on_p1.html",
        "bib211/data/01_critical_leads.json",
        "bib211/data/06d_phantom_all70_and_santoni.json",
        "bib187/data/04_santoni_zenodo_ph_zooniverse_bib.json",
        "bib75/data/01_github_repos_audit.json",
        "bib75/data/02_github_deep_and_community.json",
    ]
    for fp in safe_cache_files:
        if not os.path.exists(fp):
            continue
        txt = open(fp, errors="replace").read()
        hits = {}
        for pat in patterns:
            matches = []
            for m in re.finditer(re.escape(pat), txt):
                s = max(0, m.start() - 180)
                e = min(len(txt), m.end() + 200)
                snip = re.sub(r"\s+", " ", txt[s:e])
                matches.append(scrub_c16_text(snip))
            if matches:
                hits[pat] = matches[:10]
        results[fp] = {"size_bytes": len(txt), "hits": hits}

    # Static summary of refs/records/443965408 (C16-redacted)
    ex_path = "refs/records/443965408/exofop.json"
    if os.path.exists(ex_path):
        d = json.load(open(ex_path))
        bi = dict(d.get("basic_info", {}))
        bi.pop("k2_campaign", None)  # Strictly omit C16 coverage field!
        results["refs_exofop_443965408_c16redacted"] = {
            "basic_info_no_campaign": bi,
            "tois_count": len(d.get("tois") or []),
            "ctois_count": len(d.get("ctois") or []),
            "planet_parameters_count": len(d.get("planet_parameters") or []),
            "imaging_count": len(d.get("imaging") or []),
            "spectroscopy_count": len(d.get("spectroscopy") or []),
            "time_series_count": len(d.get("time_series") or []),
            "stellar_companions_count": len(d.get("stellar_companions") or []),
        }

    # Static summary of refs/gaia_fields/211410771/sources.csv
    gs_path = "refs/gaia_fields/211410771/sources.csv"
    if os.path.exists(gs_path):
        lines = [ln.strip() for ln in open(gs_path) if ln.strip()]
        results["refs_gaia_fields_211410771_count"] = max(0, len(lines) - 1)

    return results


def main():
    print("[Step 1] Computing C5+C18 ephemeris & aliases...", flush=True)
    ephem = compute_ephemeris_and_aliases()
    print("[Step 1] Querying SIMBAD TAP...", flush=True)
    simbad = audit_simbad()
    print("[Step 1] Querying Gaia DR3 & DR4 static tables...", flush=True)
    gaia = audit_gaia_static()
    print("[Step 1] Querying static aliases, VSX, and VizieR variable/EB catalogs...", flush=True)
    vsx_var = audit_vsx_variables_and_static_aliases()
    print("[Step 1] Scanning allowed local static caches (C16-blind)...", flush=True)
    local_c = scan_allowed_local_caches()

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
        "policy": "C16-blind, no arxiv.org, no MAST, no light curves/flux/images/spectra/RV/Gaia epochs.",
        "ephemeris_and_aliases": ephem,
        "simbad": simbad,
        "gaia_static": gaia,
        "vsx_variables_aliases": vsx_var,
        "local_allowed_caches": local_c,
    }
    out_path = "bib771/data/01_ident_simbad_gaia_vsx_local.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}", flush=True)

    # Compact console summary
    print("=== EPHEMERIS (C5 & C18 ONLY) ===")
    print("  C5 BKJD:", ephem["c5_epochs_bkjd"], "C18 BKJD:", ephem["c18_epochs_bkjd"])
    print("  Aliases:", ephem["period_aliases_d"])

    print("=== SIMBAD ===")
    print("  Target OIDs:", simbad.get("target_oids"), "Neighbor OIDs:", simbad.get("neighbor_oids"))
    if simbad.get("target_idents", {}).get("ok"):
        print("  Target idents:", [r["id"] for r in simbad["target_idents"]["rows"]])
    if simbad.get("target_hierarchy", {}).get("ok"):
        print("  Hierarchy:", simbad["target_hierarchy"]["rows"])
    if simbad.get("target_bibliography", {}).get("ok"):
        bibs = simbad["target_bibliography"]["rows"]
        print(f"  Target bibliography ({len(bibs)}):")
        for b in bibs:
            print("    ", b["main_id"], b["bibcode"], b["year"], "|", scrub_c16_text((b.get("title") or "")[:120]))
    if simbad.get("cone_180arcsec", {}).get("ok"):
        print(f"  SIMBAD 180\" cone ({simbad['cone_180arcsec']['n_rows']} objects):")
        for r in simbad["cone_180arcsec"]["rows"][:15]:
            print(f"    sep={r['sep_arcsec']:.1f}\" oid={r['oid']} main_id={r['main_id']} otype={r['otype']} nbref={r['nbref']}")
    if simbad.get("neighbor_bibliography", {}).get("ok"):
        nb = simbad["neighbor_bibliography"]["rows"]
        print(f"  Neighbor bibliography total rows: {len(nb)}")
        for r in nb[:15]:
            print("    NB:", r["main_id"], r["otype"], r["bibcode"], r["year"], "|", (r.get("title") or "")[:90])

    print("=== GAIA DR3 & DR4 STATIC ===")
    for dr in ("dr3", "dr4"):
        for tbl, res in gaia[dr].items():
            if res.get("ok"):
                if res["n_rows"] > 0:
                    print(f"  {dr.upper()} {tbl}: {res['n_rows']} rows -> {str(res['rows'][0])[:220]}")
            else:
                print(f"  {dr.upper()} {tbl}: ERR {res.get('error')}")
    print(f"  Gaia DR3 120\" cone sources: {len(gaia['neighbors_120arcsec']['neighbor_source_ids'])}")
    for tbl, res in gaia["neighbors_120arcsec"].items():
        if tbl in ("dr3_cone", "neighbor_source_ids"):
            continue
        if res.get("ok") and res["n_rows"] > 0:
            print(f"  NEIGHBOR {tbl}: {res['n_rows']} rows -> {str(res['rows'][:2])[:220]}")

    print("=== VSX & VARIABLE CATALOGS ===")
    vsx = vsx_var["aavso_vsx_live_300arcsec"]
    print("  AAVSO VSX 300\":", vsx.get("ok"), str(vsx.get("data", vsx.get("error")))[:300])
    for cat, res in vsx_var["vizier_variable_eb"].items():
        if res.get("ok") and res.get("n_rows", 0) > 0:
            print(f"  VizieR {cat}: {res['n_rows']} rows -> {str(res['rows'][:2])[:220]}")

    print("=== LOCAL SAFE CACHES ===")
    for k, v in local_c.items():
        if isinstance(v, dict) and "hits" in v:
            print(f"  {k}: hits={list(v['hits'].keys())}")
            for pat, snips in v["hits"].items():
                print(f"    pat={pat}: {snips[0][:180]}")


if __name__ == "__main__":
    main()
