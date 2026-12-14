#!/usr/bin/env python3
"""
Step 2: SIMBAD full bibliography (fixed ADQL), Gaia DR3 & DR4 strictly non-epoch
non-RV non-spectra static catalog audit (target + 120" neighbors), AAVSO VSX,
and VizieR variable/EB catalogs.
Strict constraints: single-threaded, no bytecode, no arxiv.org, no C16 data/coverage/timings,
no flux/light curves/images/spectra/RV/Gaia epochs/ExoFOP attachments.
"""
import json
import os
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib187/data", exist_ok=True)

TARGET = {
    "epic": "211718187",
    "tic": "437043712",
    "gaia": "610656186698542336",
    "twomass": "J08565583+1609374",
    "sdss": "1237667537463607574",
    "ra_deg": 134.23266022,
    "dec_deg": 16.16033299,
}


def http_get_text(url, data=None, timeout=40, headers=None):
    req_headers = {"User-Agent": "bib187-novelty-audit/1.0 (metadata-only)"}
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


def tap_json(endpoints, adql, timeout=45):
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
                return {"ok": True, "endpoint": ep, "status": res["status"], "data": parsed}
            except Exception as e:
                last = {"ok": False, "endpoint": ep, "error": f"JSON parse error: {e}", "snippet": res["text"][:300]}
        else:
            last = {"ok": False, "endpoint": ep, "error": res.get("error")}
    return last or {"ok": False, "error": "no endpoints"}


def audit_simbad_bibliography():
    eps = [
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
        "https://simbad.harvard.edu/simbad/sim-tap/sync",
    ]
    out = {}
    # Target star (17421223) and EPIC 211718187.01 (17422336)
    q_bib = """
    SELECT hr.oidref, b.main_id, r.bibcode, r.year, r.journal, r.title
    FROM has_ref AS hr
    JOIN basic AS b ON hr.oidref = b.oid
    JOIN ref AS r ON hr.oidbibref = r.oidbib
    WHERE hr.oidref IN (17421223, 17422336)
    ORDER BY r.year DESC, r.bibcode
    """
    out["target_and_planet_bib"] = tap_json(eps, q_bib)

    # Also check ALLSIMBAD identifiers of the 3 neighbors within 180" (no RV/spectra)
    q_nbib = """
    SELECT hr.oidref, b.main_id, b.otype, r.bibcode, r.year, r.title
    FROM has_ref AS hr
    JOIN basic AS b ON hr.oidref = b.oid
    JOIN ref AS r ON hr.oidbibref = r.oidbib
    WHERE hr.oidref IN (24153524, 12261625, 18642622)
    ORDER BY hr.oidref, r.year DESC
    """
    out["neighbor_bib"] = tap_json(eps, q_nbib)
    return out


def audit_gaia_static():
    """
    Strictly static Gaia DR3 & DR4 catalog tables ONLY.
    ZERO Gaia epoch photometry, ZERO spectra, ZERO radial velocity columns/tables!
    """
    eps = ["https://gea.esac.esa.int/tap-server/tap/sync"]
    gid = TARGET["gaia"]
    ra = TARGET["ra_deg"]
    dec = TARGET["dec_deg"]
    out = {"dr3": {}, "dr4": {}, "neighbors_120arcsec": {}}

    # 1. Gaia DR3 gaia_source (strictly astrometry/photometry/variability flags; NO RV/spectra)
    out["dr3"]["gaia_source"] = tap_json(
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

    # 2. Gaia DR3 variability & NSS tables (strictly non-RV, non-epoch)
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
        out["dr3"][tbl] = tap_json(eps, f"SELECT * FROM {tbl} WHERE source_id = {gid}")

    # 3. Gaia DR4 gaia_source (strictly astrometry/photometry/variability flags; NO RV/spectra)
    out["dr4"]["gaia_source"] = tap_json(
        eps,
        f"""
        SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
               phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
               ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
               phot_variable_flag, non_single_star
        FROM gaiadr4.gaia_source
        WHERE source_id = {gid}
        """,
    )

    # 4. Gaia DR4 exoplanet/transit/EB/vari/NSS tables (strictly non-RV, non-epoch)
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
        out["dr4"][tbl] = tap_json(eps, f"SELECT * FROM {tbl} WHERE source_id = {gid}")

    # 5. Neighbors within 120" in Gaia DR3 (static source + variability/EB/transit flags)
    out["neighbors_120arcsec"]["dr3_cone"] = tap_json(
        eps,
        f"""
        SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe, phot_variable_flag, non_single_star,
               DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
        FROM gaiadr3.gaia_source
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.0333333))
        ORDER BY sep_arcsec ASC
        """,
    )

    # Check if ANY neighbor within 120" is in Gaia DR3/DR4 EB, planetary transit, or exoplanet candidates
    n_ids = []
    dr3_cone = out["neighbors_120arcsec"]["dr3_cone"]
    if dr3_cone.get("ok"):
        for row in dr3_cone["data"].get("data", []):
            n_ids.append(str(row[0]))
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
            out["neighbors_120arcsec"][tbl] = tap_json(eps, f"SELECT * FROM {tbl} WHERE source_id IN ({in_ids})")

    return out


def vizier_tsv(source, ra, dec, radius_arcsec=180.0, extra_params=None):
    # CfA VizieR mirror (reliable and fast)
    params = {
        "-source": source,
        "-c": f"{ra:.7f} {dec:+.7f}",
        "-c.rs": str(radius_arcsec),
        "-out.max": "200",
        "-out.add": "_r",
    }
    if extra_params:
        params.update(extra_params)
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
    res = http_get_text(url, timeout=40)
    if not res.get("ok"):
        # fallback to CDS
        url2 = "https://vizier.cds.unistra.fr/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
        res = http_get_text(url2, timeout=40)
    if not res.get("ok"):
        return {"ok": False, "error": res.get("error")}
    lines = [ln for ln in res["text"].splitlines() if ln.strip() and not ln.startswith("#")]
    # Skip unit/dashed separator lines after header
    rows = []
    header = None
    for ln in lines:
        if header is None:
            header = ln.split("\t")
            continue
        if set(ln.replace("\t", "").strip()) <= {"-"}:
            continue
        # skip unit row if it immediately follows header and has no digits in _r
        parts = ln.split("\t")
        if len(rows) == 0 and header and header[0] == "_r":
            try:
                float(parts[0])
            except ValueError:
                continue
        rows.append(dict(zip(header, parts)))
    return {"ok": True, "source": source, "n_rows": len(rows), "rows": rows[:50]}


def audit_vsx_and_variables():
    ra = TARGET["ra_deg"]
    dec = TARGET["dec_deg"]
    out = {}

    # 1. AAVSO VSX live JSON API (cone 300" = 5 arcmin)
    vsx_url = f"https://www.aavso.org/vsx/index.php?view=api.list&ra={ra:.6f}&dec={dec:.6f}&radius=0.08333&format=json"
    res = http_get_text(vsx_url, timeout=35)
    if res.get("ok"):
        try:
            out["aavso_vsx_live_300arcsec"] = {"ok": True, "data": json.loads(res["text"])}
        except Exception as e:
            out["aavso_vsx_live_300arcsec"] = {"ok": False, "error": str(e), "snippet": res["text"][:400]}
    else:
        out["aavso_vsx_live_300arcsec"] = res

    # 2. VizieR variable / EB catalogs (180" cone)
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
    ]
    out["vizier_variable_eb"] = {}
    for cat, rad in var_catalogs:
        out["vizier_variable_eb"][cat] = vizier_tsv(cat, ra, dec, radius_arcsec=rad)

    return out


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
        "simbad_bib": audit_simbad_bibliography(),
        "gaia_static": audit_gaia_static(),
        "vsx_and_variables": audit_vsx_and_variables(),
    }
    out_path = "bib187/data/02_simbad_bib_gaia_vsx_eb.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")

    # Compact console summary
    sb = out["simbad_bib"]["target_and_planet_bib"]
    if sb.get("ok"):
        rows = sb["data"].get("data", [])
        print(f"SIMBAD target/planet bib rows: {len(rows)}")
        for r in rows:
            print("  SIMBAD BIB:", r)
    else:
        print("SIMBAD bib error:", sb)

    g3 = out["gaia_static"]["dr3"]
    print("Gaia DR3 gaia_source:", g3["gaia_source"].get("data", {}).get("data") if g3["gaia_source"].get("ok") else g3["gaia_source"])
    for k, v in g3.items():
        if k == "gaia_source":
            continue
        if v.get("ok"):
            nrows = len(v["data"].get("data", []))
            if nrows > 0:
                print(f"  DR3 {k}: {nrows} rows ->", v["data"].get("data"))
        else:
            print(f"  DR3 {k}: ERR {v.get('error')}")

    g4 = out["gaia_static"]["dr4"]
    print("Gaia DR4 gaia_source:", g4["gaia_source"].get("data", {}).get("data") if g4["gaia_source"].get("ok") else g4["gaia_source"])
    for k, v in g4.items():
        if k == "gaia_source":
            continue
        if v.get("ok"):
            nrows = len(v["data"].get("data", []))
            if nrows > 0:
                print(f"  DR4 {k}: {nrows} rows ->", v["data"].get("data"))
        else:
            print(f"  DR4 {k}: ERR {v.get('error')}")

    nb = out["gaia_static"]["neighbors_120arcsec"]
    print(f"Gaia DR3 neighbors within 120\": {len(nb.get('neighbor_source_ids', []))}")
    for k, v in nb.items():
        if k in ("dr3_cone", "neighbor_source_ids"):
            continue
        if v.get("ok") and len(v["data"].get("data", [])) > 0:
            print(f"  NEIGHBOR {k}: {len(v['data']['data'])} rows")

    vsx = out["vsx_and_variables"]["aavso_vsx_live_300arcsec"]
    print("AAVSO VSX live 300\":", vsx.get("ok"), str(vsx.get("data", vsx.get("error")))[:300])
    for cat, res in out["vsx_and_variables"]["vizier_variable_eb"].items():
        if res.get("ok") and res.get("n_rows", 0) > 0:
            print(f"  VizieR {cat}: {res['n_rows']} rows -> {res['rows'][:2]}")


if __name__ == "__main__":
    main()
