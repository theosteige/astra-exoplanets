#!/usr/bin/env python3
"""
Step 2: Gaia DR3 & DR4 strictly static catalog audit (ZERO epochs, ZERO RV, ZERO spectra)
for all 4 targets + 120" neighbors, AAVSO VSX live API (300"), and C16-blind VizieR
variable, EB, binarity, rotation, and Praesepe/M44 cluster catalogs.

Strict compliance:
- Single-threaded, no bytecode, C16-blind, no arxiv.org/MAST/ExoFOP.
- Zero time series, pixels, spectra, individual photometry, or RV data.
"""
import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk3/data", exist_ok=True)

TARGETS = [
    {"key": "T1_211423671", "epic": "211423671", "tic": "337608147", "gaia": "602129783262924544", "ra": 130.23675, "dec": 11.99544},
    {"key": "T2_211908826", "epic": "211908826", "tic": "175231884", "gaia": "659698219229186688", "ra": 129.73725, "dec": 18.85814},
    {"key": "T3_211934092", "epic": "211934092", "tic": "184914188", "gaia": "661068932271565696", "ra": 131.36096, "dec": 19.23686},
    {"key": "T4_211642289", "epic": "211642289", "tic": "21336595",  "gaia": "657573550446835712", "ra": 130.02038, "dec": 15.12922},
]

C16_BKJD_MIN = 3255.0
C16_BKJD_MAX = 3355.0
BANNED_PREFIXES = ("J/AJ/156/78", "J/AJ/162/259/table2", "J/ApJ/926/191")


def http_get_text(url, data=None, timeout=40):
    low = url.lower()
    if any(b in low for b in ("arxiv.org", "mast.stsci.edu", "exofop.ipac.caltech.edu")):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    headers = {"User-Agent": "bibk3-priority-audit/1.0 (metadata-only; c16-blind)"}
    if data is not None:
        encoded = urllib.parse.urlencode(data).encode("utf-8")
        req = urllib.request.Request(url, data=encoded, headers=headers)
    else:
        req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return {"ok": True, "status": resp.getcode(), "text": resp.read().decode("utf-8", errors="replace")}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def tap_json(endpoint, adql, timeout=45):
    res = http_get_text(
        endpoint,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
        timeout=timeout,
    )
    if not res.get("ok"):
        return {"ok": False, "error": res.get("error")}
    try:
        d = json.loads(res["text"])
        cols = [c["name"] for c in d.get("metadata", [])]
        rows = [dict(zip(cols, r)) for r in d.get("data", [])]
        return {"ok": True, "n_rows": len(rows), "rows": rows}
    except Exception as e:
        return {"ok": False, "error": f"JSON parse error: {e}", "snippet": res["text"][:250]}


def is_c16_row(row):
    for k, v in row.items():
        kl = k.lower().strip()
        vs = str(v).strip()
        if kl in ("camp", "c", "campaign", "k2c", "cnum", "cam"):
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


def vizier_query(source, ra, dec, radius_arcsec=180.0, extra_params=None):
    for b in BANNED_PREFIXES:
        if source.startswith(b):
            return {"ok": False, "error": f"Blocked by C16-blind policy: {source}"}
    params = {
        "-source": source,
        "-c": f"{ra:.7f} {dec:+.7f}",
        "-c.rs": str(radius_arcsec),
        "-out.max": "200",
        "-out.add": "_r",
    }
    if extra_params:
        params.update(extra_params)
    last_err = None
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
        res = http_get_text(url, timeout=22)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["text"])
            kept_tables = []
            total_rows = 0
            for t in tables:
                tname = t["table"] or source
                if any(b in tname for b in BANNED_PREFIXES):
                    continue
                rows = [r for r in t["rows"] if not is_c16_row(r)]
                if rows:
                    total_rows += len(rows)
                    kept_tables.append({"table": tname, "n_rows": len(rows), "rows": rows[:40]})
            return {"ok": True, "source": source, "n_rows": total_rows, "tables": kept_tables}
        last_err = res.get("error")
    return {"ok": False, "source": source, "error": last_err}


def audit_gaia_batch(targets):
    """Batched static Gaia DR3 & DR4 catalog audit (ZERO RV, ZERO spectra, ZERO epochs!)."""
    ep = "https://gea.esac.esa.int/tap-server/tap/sync"
    gids = [t["gaia"] for t in targets]
    in_gids = ", ".join(gids)
    out = {"targets_dr3": {}, "targets_dr4": {}, "neighbors_by_target": {}}

    # 1. Gaia DR3 gaia_source (strictly static astrometry/photometry/flags; NO RV/spectra!)
    out["targets_dr3"]["gaia_source"] = tap_json(
        ep,
        f"""
        SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
               phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
               ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
               phot_variable_flag, non_single_star, in_qso_candidates, in_galaxy_candidates
        FROM gaiadr3.gaia_source
        WHERE source_id IN ({in_gids})
        """,
    )

    # Update target coords from Gaia DR3 if present
    coord_map = {}
    if out["targets_dr3"]["gaia_source"].get("ok"):
        for r in out["targets_dr3"]["gaia_source"]["rows"]:
            coord_map[str(r["source_id"])] = (float(r["ra"]), float(r["dec"]))
    for t in targets:
        if t["gaia"] in coord_map:
            t["ra"], t["dec"] = coord_map[t["gaia"]]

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
        # Exclude RV-specific columns from nss_two_body_orbit by selecting non-RV orbital metadata only
        if tbl == "gaiadr3.nss_two_body_orbit":
            q = f"SELECT source_id, nss_solution_type, period, period_error, eccentricity, inclination, goodness_of_fit, significance FROM {tbl} WHERE source_id IN ({in_gids})"
        else:
            q = f"SELECT * FROM {tbl} WHERE source_id IN ({in_gids})"
        out["targets_dr3"][tbl] = tap_json(ep, q)

    # 3. Gaia DR4 gaia_source (strictly static astrometry/photometry/flags; NO RV/spectra!)
    out["targets_dr4"]["gaia_source"] = tap_json(
        ep,
        f"""
        SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
               phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
               phot_variable_flag
        FROM gaiadr4.gaia_source
        WHERE source_id IN ({in_gids})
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
        "gaiadr4.nss_acceleration_astro",
        "gaiadr4.nss_vim_fl",
        "gaiadr4.nss_multiplicity",
        "gaiadr4.nss_resolved_pair",
        "gaiadr4.nss_multiple_orbits",
        "gaiadr4.spurious_signal",
    ]
    for tbl in dr4_tables:
        if tbl == "gaiadr4.nss_two_body_orbit":
            q = f"SELECT source_id, nss_solution_type, period, period_error, eccentricity, goodness_of_fit, significance FROM {tbl} WHERE source_id IN ({in_gids})"
        else:
            q = f"SELECT * FROM {tbl} WHERE source_id IN ({in_gids})"
        out["targets_dr4"][tbl] = tap_json(ep, q)

    # 4. Neighbors within 120" for each target + batch-check their EB/transit/NSS/rot flags
    all_nb_ids = set()
    for t in targets:
        ra, dec = t["ra"], t["dec"]
        cone = tap_json(
            ep,
            f"""
            SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, pmra, pmdec, ruwe,
                   phot_variable_flag, non_single_star,
                   DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
            FROM gaiadr3.gaia_source
            WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.0333333))
            ORDER BY sep_arcsec ASC
            """,
        )
        n_ids = []
        if cone.get("ok"):
            for r in cone["rows"]:
                sid = str(r["source_id"])
                n_ids.append(sid)
                if sid != t["gaia"]:
                    all_nb_ids.add(sid)
        out["neighbors_by_target"][t["key"]] = {
            "n_sources_120arcsec": len(n_ids),
            "cone": cone,
        }

    if all_nb_ids:
        in_nb = ", ".join(sorted(all_nb_ids))
        out["neighbors_vari_eb_nss"] = {}
        for tbl in (
            "gaiadr3.vari_eclipsing_binary",
            "gaiadr3.vari_planetary_transit",
            "gaiadr3.vari_rotation_modulation",
            "gaiadr3.nss_two_body_orbit",
            "gaiadr4.gaia_exoplanet_candidates",
            "gaiadr4.vari_planetary_transit",
            "gaiadr4.vari_eclipsing_binary",
            "gaiadr4.vari_rotation_modulation",
            "gaiadr4.nss_two_body_orbit",
        ):
            if "nss_two_body_orbit" in tbl:
                q = f"SELECT source_id, nss_solution_type, period, period_error, eccentricity FROM {tbl} WHERE source_id IN ({in_nb})"
            else:
                q = f"SELECT * FROM {tbl} WHERE source_id IN ({in_nb})"
            out["neighbors_vari_eb_nss"][tbl] = tap_json(ep, q)

    return out


def audit_vsx_var_rot_target(t):
    ra, dec = t["ra"], t["dec"]
    out = {}

    # 1. AAVSO VSX live JSON API (300" = 0.08333 deg)
    vsx_url = f"https://www.aavso.org/vsx/index.php?view=api.list&ra={ra:.6f}&dec={dec:.6f}&radius=0.08333&format=json"
    res = http_get_text(vsx_url, timeout=30)
    if res.get("ok"):
        try:
            out["aavso_vsx_live_300arcsec"] = {"ok": True, "data": json.loads(res["text"])}
        except Exception as e:
            out["aavso_vsx_live_300arcsec"] = {"ok": False, "error": str(e), "snippet": res["text"][:300]}
    else:
        out["aavso_vsx_live_300arcsec"] = res

    # 2. Variable / EB / Rotation / Cluster catalogs in VizieR (C16-blind)
    catalogs = [
        ("VSX_vizier", "B/vsx/vsx", 300.0, None),
        ("GCVS", "B/gcvs/gcvs_cat", 300.0, None),
        ("ASASSN_var", "II/366/catv2021", 180.0, None),
        ("ZTF_Chen2020", "J/ApJS/249/18/table2", 180.0, None),
        ("ATLAS_Heinze2018", "J/AJ/156/241/table4", 180.0, None),
        ("CRTS_var", "J/ApJS/213/9/table3", 180.0, None),
        ("ZTF_Arevalo2026", "J/A+A/705/A247", 180.0, None),
        ("GaiaDR3_EB", "I/358/veb", 180.0, None),
        ("Prsa2022_TESS_EB", "J/ApJS/258/16/tess-ebs", 300.0, None),
        ("Kirk2016_K2_EB", "J/MNRAS/452/3561", 300.0, None),
        ("Armstrong2015_K2var", "J/A+A/579/A19", 300.0, None),
        ("Armstrong2016_K2var", "J/MNRAS/456/2260", 300.0, None),
        # Praesepe / M44 & K2 Rotation / Cluster / Binarity catalogs (C16-blind!)
        ("Rebull2017_Praesepe_C5", "J/ApJ/839/92", 60.0, None),
        ("Douglas2017_Praesepe_C5", "J/ApJ/842/83", 60.0, None),
        ("Douglas2019_Praesepe_rot", "J/ApJ/879/100", 60.0, None),
        ("Rampalli2021_Praesepe_rot", "J/ApJ/921/167", 60.0, None),
        ("ReinholdHekker2020_C5", "J/A+A/635/A43/table2", 60.0, {"Campaign": "5"}),
        ("ReinholdHekker2020_C18", "J/A+A/635/A43/table2", 60.0, {"Campaign": "18"}),
        ("Libralato2016_M44_C5", "J/MNRAS/463/1780", 30.0, None),
        ("Rizzuto2017_M44_C5", "J/AJ/154/224", 120.0, None),
        ("CantatGaudin2018_OC", "J/A+A/618/A93", 30.0, None),
        ("CantatGaudin2020_OC", "J/A+A/640/A1", 30.0, None),
        ("HuntReffert2023_OC", "J/A+A/673/A114", 30.0, None),
        ("HardegreeUllman2023_bin", "J/AJ/165/267/table1", 60.0, None),
        ("Kervella2022_CPM", "J/A+A/657/A7/tablea3", 60.0, None),
        ("ElBadry2021_widebin", "J/MNRAS/506/2269", 30.0, None),
    ]
    out["vizier_var_eb_rot"] = {}
    for label, cat, rad, extra in catalogs:
        r = vizier_query(cat, ra, dec, radius_arcsec=rad, extra_params=extra)
        out["vizier_var_eb_rot"][label] = r
        if r.get("ok") and r.get("n_rows", 0) > 0:
            print(f"    [{t['key']}] HIT {label}: {r['n_rows']} rows -> {r['tables'][0]['rows'][:2]}", flush=True)
    return out


def main():
    print("[Step 2.1] Gaia DR3 & DR4 batched static catalog audit...", flush=True)
    gaia = audit_gaia_batch(TARGETS)

    print("\n--- Gaia DR3 target summary ---", flush=True)
    for r in gaia["targets_dr3"]["gaia_source"].get("rows", []):
        print(
            f"  DR3 {r['source_id']}: G={r['phot_g_mean_mag']} BP-RP={r['bp_rp']} plx={r['parallax']} pm=({r['pmra']},{r['pmdec']}) RUWE={r['ruwe']} IPD_mp={r['ipd_frac_multi_peak']} var={r['phot_variable_flag']} nss={r['non_single_star']}",
            flush=True,
        )
    for tbl, res in gaia["targets_dr3"].items():
        if tbl == "gaia_source":
            continue
        if res.get("ok") and res.get("n_rows", 0) > 0:
            print(f"  DR3 HIT {tbl}: {res['rows']}", flush=True)

    print("\n--- Gaia DR4 target summary ---", flush=True)
    for r in gaia["targets_dr4"]["gaia_source"].get("rows", []):
        print(
            f"  DR4 {r['source_id']}: G={r['phot_g_mean_mag']} BP-RP={r['bp_rp']} plx={r['parallax']} RUWE={r['ruwe']} var={r['phot_variable_flag']}",
            flush=True,
        )
    for tbl, res in gaia["targets_dr4"].items():
        if tbl == "gaia_source":
            continue
        if res.get("ok") and res.get("n_rows", 0) > 0:
            print(f"  DR4 HIT {tbl}: {res['rows']}", flush=True)

    print("\n--- Gaia Neighbors vari/EB/NSS hits ---", flush=True)
    for tbl, res in gaia.get("neighbors_vari_eb_nss", {}).items():
        if res.get("ok") and res.get("n_rows", 0) > 0:
            print(f"  NB HIT {tbl}: {res['n_rows']} rows", flush=True)

    print("\n[Step 2.2] AAVSO VSX & VizieR variable/EB/rotation/cluster audit...", flush=True)
    vsx_var = {}
    for t in TARGETS:
        print(f"  Auditing {t['key']} (ra={t['ra']:.6f}, dec={t['dec']:.6f})...", flush=True)
        vsx_var[t["key"]] = audit_vsx_var_rot_target(t)
        v = vsx_var[t["key"]]["aavso_vsx_live_300arcsec"]
        if v.get("ok"):
            vo = v["data"].get("VSXObjects", {}) if isinstance(v["data"], dict) else {}
            objs = vo.get("VSXObject", []) if isinstance(vo, dict) else []
            if isinstance(objs, dict):
                objs = [objs]
            print(f"    [{t['key']}] VSX live 300\": {len(objs)} objects -> {[(o.get('Name'), o.get('VariabilityType'), o.get('Period')) for o in objs[:5]]}", flush=True)
        else:
            print(f"    [{t['key']}] VSX live err: {v.get('error')}", flush=True)

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C16-blind, strictly static catalogs, zero RV/spectra/epochs",
        "targets_resolved_coords": TARGETS,
        "gaia_static": gaia,
        "vsx_and_var_rot": vsx_var,
    }
    out_path = "bibk3/data/02_gaia_vsx_eb_rot_neighbors.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
