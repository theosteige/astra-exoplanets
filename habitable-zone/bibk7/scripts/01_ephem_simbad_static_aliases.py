#!/usr/bin/env python3
"""
Step 1: Strictly C5/C6-only ephemeris/harmonic arithmetic, SIMBAD TAP resolution
(aliases, hierarchies, 180" neighbors, server-side C16/17/18-filtered two-step bibliography),
VizieR static identity/astrometry/neighbor catalogs (Gaia DR3 I/355 non-RV columns ONLY,
TIC v8.2, Huber+2016 EPIC, AllWISE, UCAC4), and read-only scan of safe C5/general local caches.

Strict compliance:
- Single-threaded, PYTHONDONTWRITEBYTECODE=1, python3 -B.
- ZERO arxiv.org, MAST, ExoFOP, or ESA Gaia TAP requests.
- ZERO flux, photometry series, images/pixels, spectra, RV, or epoch products.
- Strictly C5/C6-only holdout integrity: zero C16/C17/C18 coverage, times, or reports.
"""
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibk7/data", exist_ok=True)
os.makedirs("bibk7/reports", exist_ok=True)

BJD_OFFSET = 2454833.0
MJD_OFFSET = 2400000.5

# Strictly C5 and C6 campaign windows only (NEVER project to C16/C17/C18!)
CAMP_WIN = {
    5: (2305.0, 2384.0),
    6: (2384.0, 2468.0),
}

TARGETS = [
    {
        "key": "T1_211950843",
        "group": "sparse",
        "camp": 5,
        "epic": "211950843",
        "tic": "332025168",
        "gaia": "660713652576989184",
        "twomass": "J08494627+1929078",
        "ra_approx": 132.442792,
        "dec_approx": 19.485500,
        "signal_type": "single",
        "epochs_bkjd": [2309.1786911],
        "dur_hr": 3.08,
        "periods_d": [],
        "period_range_d": [73.0, 92.0],
    },
    {
        "key": "T2_211949497",
        "group": "sparse",
        "camp": 5,
        "epic": "211949497",
        "tic": "184896289",
        "gaia": "661134662450932736",
        "twomass": "J08441192+1927544",
        "ra_approx": 131.049667,
        "dec_approx": 19.465111,
        "signal_type": "duo",
        "epochs_bkjd": [2308.7767449, 2364.7031797],
        "dur_hr": None,
        "periods_d": [55.92643476],
    },
    {
        "key": "T3_212456147",
        "group": "sparse",
        "camp": 6,
        "epic": "212456147",
        "tic": "422287868",
        "gaia": "3609749626641339008",
        "twomass": "J13304840-1340100",
        "ra_approx": 202.701667,
        "dec_approx": -13.669444,
        "signal_type": "duo",
        "epochs_bkjd": [2387.5078960, 2450.4838814],
        "dur_hr": None,
        "periods_d": [31.48799268, 62.97598536],
    },
    {
        "key": "T4_212552611",
        "group": "sparse",
        "camp": 6,
        "epic": "212552611",
        "tic": "196686913",
        "gaia": "3611361476327255168",
        "twomass": "J13315109-1137029",
        "ra_approx": 202.962875,
        "dec_approx": -11.617472,
        "signal_type": "duo",
        "epochs_bkjd": [2408.7518899, 2461.7222813],
        "dur_hr": None,
        "periods_d": [52.97039132],
    },
    {
        "key": "T5_211894013",
        "group": "periodic",
        "camp": 5,
        "epic": "211894013",
        "tic": "178246688",
        "gaia": "662620102661084032",
        "twomass": "J08314103+1838190",
        "ra_approx": 127.920958,
        "dec_approx": 18.638611,
        "signal_type": "periodic",
        "epochs_bkjd": [2318.993827, 2307.875742],
        "dur_hr": None,
        "periods_d": [24.10626504, 24.74630987],
        "alt_solution": {"period_d": 24.74630987, "t0_bkjd": 2307.875742},
    },
    {
        "key": "T6_211597295",
        "group": "periodic",
        "camp": 5,
        "epic": "211597295",
        "tic": "21276947",
        "gaia": "609490360775971712",
        "twomass": "J08384795+1430136",
        "ra_approx": 129.699792,
        "dec_approx": 14.503778,
        "signal_type": "periodic",
        "epochs_bkjd": [2322.002102],
        "dur_hr": None,
        "periods_d": [29.44992943],
    },
    {
        "key": "T7_212694315",
        "group": "periodic",
        "camp": 6,
        "epic": "212694315",
        "tic": "2558005",
        "gaia": "3618970577828498048",
        "twomass": "J13521709-0824026",
        "ra_approx": 208.071208,
        "dec_approx": -8.400722,
        "signal_type": "periodic",
        "epochs_bkjd": [2389.91351],
        "dur_hr": None,
        "periods_d": [36.50392363],
    },
]

BLOCKED_HOSTS = (
    "arxiv.org",
    "mast.stsci.edu",
    "exofop.ipac.caltech.edu",
    "gea.esac.esa.int",
)

# Strictly excluded reserved-campaign bibcodes (C16/C17/C18 & multi-campaign coverage lists)
RESERVED_BIBCODES = (
    "2018AJ....156...78Y",   # Yu+2018 C16
    "2018ApJS..239....5C",   # Crossfield+2018 C17
    "2021MNRAS.508..195D",   # de Leon+2021 C18
    "2021AJ....162..259Z",   # Zink+2021 Scaling K2 IV (all-campaign coverage)
    "2022ApJ...926..191Z",   # Zinn+2022 K2 GAP DR3
    "2020AJ....159..187D",   # Dholakia+2020 non-consecutive multi-campaign
    "2022MNRAS.509.1075C",   # Castro-Gonzalez+2022 K2-OjOS C12-C18
    "2020A&A...642A.121C",   # Castro-Gonzalez+2020 C12-C18
    "2021ApJ...921..167R",   # Rampalli+2021 Praesepe C5+C16+C18
)
RESERVED_RE = re.compile(
    r"\b(?:C16|C17|C18|Campaign\s*1[678]|GO1[678]\d{3}|C5\s*[-–]\s*C1[68]|C6\s*[-–]\s*C17|C16\s*[-–]\s*C18)\b",
    re.IGNORECASE,
)


def is_reserved_ref(bibcode, title):
    if bibcode and bibcode.strip() in RESERVED_BIBCODES:
        return True
    if title and RESERVED_RE.search(title):
        return True
    return False


def http_fetch(url, data=None, timeout=30):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    headers = {"User-Agent": "bibk7-c5c6-prior-art-audit/1.0 (metadata-only; holdout-blind)"}
    if data is not None:
        encoded = urllib.parse.urlencode(data).encode("utf-8")
        req = urllib.request.Request(url, data=encoded, headers=headers)
    else:
        req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read(2_500_000).decode("utf-8", errors="replace")
            return {"ok": True, "status": resp.getcode(), "text": raw}
    except urllib.error.HTTPError as e:
        return {"ok": False, "status": e.code, "error": e.read(300).decode("utf-8", errors="replace")}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def simbad_tap_query(adql):
    endpoints = (
        "https://simbad.harvard.edu/simbad/sim-tap/sync",
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
    )
    last = None
    for ep in endpoints:
        res = http_fetch(
            ep,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
            timeout=35,
        )
        if res.get("ok"):
            try:
                d = json.loads(res["text"])
                cols = [c["name"] for c in d.get("metadata", [])]
                rows = [dict(zip(cols, r)) for r in d.get("data", [])]
                return {"ok": True, "endpoint": ep, "n_rows": len(rows), "rows": rows}
            except Exception as e:
                last = {"ok": False, "endpoint": ep, "error": f"JSON parse: {e}"}
        else:
            last = {"ok": False, "endpoint": ep, "error": res.get("error")}
    return last or {"ok": False, "error": "SIMBAD TAP failed"}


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


def vizier_query(source, params):
    q = {"-source": source, "-out.max": "200"}
    q.update(params)
    last_err = None
    for host in ("https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"):
        url = f"{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        res = http_fetch(url, timeout=22)
        if res.get("ok"):
            tables = parse_vizier_tsv(res["text"])
            kept = []
            tot = 0
            for tb in tables:
                if tb["rows"]:
                    tot += len(tb["rows"])
                    kept.append({"table": tb["table"] or source, "n_rows": len(tb["rows"]), "rows": tb["rows"][:60]})
            return {"ok": True, "source": source, "n_rows": tot, "tables": kept}
        last_err = res.get("error")
    return {"ok": False, "source": source, "error": last_err}


def compute_ephemeris(t):
    camp = t["camp"]
    win = CAMP_WIN[camp]
    sols = []
    if t["signal_type"] == "single":
        e0 = t["epochs_bkjd"][0]
        sols.append({
            "label": "single",
            "epochs_in_camp_bkjd": [round(e0, 6)],
            "epochs_in_camp_bjd": [round(e0 + BJD_OFFSET, 6)],
            "epochs_in_camp_mjd": [round(e0 + BJD_OFFSET - MJD_OFFSET, 6)],
            "dur_hr": t["dur_hr"],
            "period_range_d": t["period_range_d"],
        })
    elif t["signal_type"] == "duo":
        for p in t["periods_d"]:
            t0 = t["epochs_bkjd"][0]
            eps = []
            for n in range(-4, 6):
                e = t0 + n * p
                if win[0] <= e <= win[1]:
                    eps.append(round(e, 6))
            aliases = {f"P/{k}": round(p / k, 6) for k in (1, 2, 3, 4)}
            aliases["2P"] = round(2 * p, 6)
            sols.append({
                "label": f"P={p:.5f}",
                "period_d": p,
                "t0_bkjd": t0,
                "epochs_in_camp_bkjd": eps,
                "epochs_in_camp_bjd": [round(e + BJD_OFFSET, 6) for e in eps],
                "epochs_in_camp_mjd": [round(e + BJD_OFFSET - MJD_OFFSET, 6) for e in eps],
                "period_aliases_d": aliases,
            })
    else:
        pairs = [(t["periods_d"][0], t["epochs_bkjd"][0], "primary")]
        if "alt_solution" in t:
            pairs.append((t["alt_solution"]["period_d"], t["alt_solution"]["t0_bkjd"], "alternative"))
        for p, t0, lbl in pairs:
            eps = []
            for n in range(-5, 6):
                e = t0 + n * p
                if win[0] <= e <= win[1]:
                    eps.append(round(e, 6))
            aliases = {f"P/{k}": round(p / k, 6) for k in (1, 2, 3, 4)}
            aliases["2P"] = round(2 * p, 6)
            sols.append({
                "label": lbl,
                "period_d": p,
                "t0_bkjd": t0,
                "epochs_in_camp_bkjd": eps,
                "epochs_in_camp_bjd": [round(e + BJD_OFFSET, 6) for e in eps],
                "epochs_in_camp_mjd": [round(e + BJD_OFFSET - MJD_OFFSET, 6) for e in eps],
                "period_aliases_d": aliases,
            })
    return {
        "campaign": f"C{camp}",
        "campaign_window_bkjd": list(win),
        "solutions": sols,
        "note": f"Strictly C{camp} epochs only; C16/C17/C18 projections omitted.",
    }


def audit_simbad_target(t):
    ra, dec = t["ra_approx"], t["dec_approx"]
    out = {}
    id_terms = [
        f"EPIC {t['epic']}",
        f"TIC {t['tic']}",
        f"Gaia DR3 {t['gaia']}",
        f"Gaia DR2 {t['gaia']}",
        f"2MASS {t['twomass']}",
    ]
    in_clause = ", ".join(f"'{x}'" for x in id_terms)
    out["direct_id_lookup"] = simbad_tap_query(
        f"""
        SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec,
               b.plx_value, b.sp_type, b.nbref, i.id AS matched_id
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        WHERE i.id IN ({in_clause})
        """
    )
    if out["direct_id_lookup"].get("ok") and out["direct_id_lookup"]["rows"]:
        r0 = out["direct_id_lookup"]["rows"][0]
        if r0.get("ra") is not None and r0.get("dec") is not None:
            ra, dec = float(r0["ra"]), float(r0["dec"])
            out["simbad_ra_deg"] = ra
            out["simbad_dec_deg"] = dec

    out["cone_180arcsec"] = simbad_tap_query(
        f"""
        SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec,
               b.plx_value, b.sp_type, b.nbref,
               DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra}, {dec})) * 3600.0 AS sep_arcsec
        FROM basic AS b
        WHERE 1 = CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra}, {dec}, 0.05))
        ORDER BY sep_arcsec ASC
        """
    )

    target_oids = set()
    neighbor_oids = set()
    if out["direct_id_lookup"].get("ok"):
        for r in out["direct_id_lookup"]["rows"]:
            target_oids.add(r["oid"])
    if out["cone_180arcsec"].get("ok"):
        for r in out["cone_180arcsec"]["rows"]:
            sep = r.get("sep_arcsec")
            if sep is not None and sep <= 10.0:
                target_oids.add(r["oid"])
            else:
                neighbor_oids.add(r["oid"])
    out["target_oids"] = sorted(target_oids)
    out["neighbor_oids"] = sorted(neighbor_oids)

    if target_oids:
        oid_list = ", ".join(str(x) for x in sorted(target_oids))
        out["target_idents"] = simbad_tap_query(
            f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id"
        )
        out["target_hierarchy"] = simbad_tap_query(
            f"""
            SELECT h.parent, bp.main_id AS parent_id, bp.otype AS parent_otype,
                   h.child, bc.main_id AS child_id, bc.otype AS child_otype
            FROM h_link AS h
            JOIN basic AS bp ON h.parent = bp.oid
            JOIN basic AS bc ON h.child = bc.oid
            WHERE h.parent IN ({oid_list}) OR h.child IN ({oid_list})
            """
        )
        # Two-step bibliography with SERVER-SIDE exclusion of C16/C17/C18 bibcodes & titles
        hr = simbad_tap_query(f"SELECT oidref, oidbibref FROM has_ref WHERE oidref IN ({oid_list})")
        if hr.get("ok"):
            oidbibs = sorted({str(r["oidbibref"]) for r in hr["rows"] if r.get("oidbibref") is not None})
            if oidbibs:
                excl_bib = ", ".join(f"'{b}'" for b in RESERVED_BIBCODES)
                q_ref = f"""
                SELECT oidbib, bibcode, title
                FROM ref
                WHERE oidbib IN ({','.join(oidbibs)})
                  AND bibcode NOT IN ({excl_bib})
                  AND LOWER(title) NOT LIKE '%campaign 16%'
                  AND LOWER(title) NOT LIKE '%campaign 17%'
                  AND LOWER(title) NOT LIKE '%campaign 18%'
                  AND LOWER(title) NOT LIKE '% c16%'
                  AND LOWER(title) NOT LIKE '% c17%'
                  AND LOWER(title) NOT LIKE '% c18%'
                ORDER BY bibcode DESC
                """
                bib_res = simbad_tap_query(q_ref)
                if bib_res.get("ok"):
                    clean = [r for r in bib_res["rows"] if not is_reserved_ref(r.get("bibcode"), r.get("title"))]
                    bib_res["n_rows"] = len(clean)
                    bib_res["rows"] = clean
                out["target_bibliography"] = bib_res
            else:
                out["target_bibliography"] = {"ok": True, "n_rows": 0, "rows": []}
        else:
            out["target_bibliography"] = hr

    if neighbor_oids and out["cone_180arcsec"].get("ok"):
        near_nb = [
            r["oid"] for r in out["cone_180arcsec"]["rows"]
            if r["oid"] in neighbor_oids and (r.get("sep_arcsec") or 999) <= 90.0
        ]
        if near_nb:
            n_list = ", ".join(str(x) for x in sorted(set(near_nb)))
            out["near_neighbor_idents_90arcsec"] = simbad_tap_query(
                f"SELECT oidref, id FROM ident WHERE oidref IN ({n_list}) ORDER BY oidref, id"
            )
    return out


def audit_vizier_static_id_and_gaia(t, ra, dec):
    """Static VizieR Gaia DR3 (strictly non-RV, non-epoch columns), TIC v8.2, Huber+2016 EPIC, AllWISE, UCAC4."""
    out = {}
    # Strictly whitelist static astrometry/photometry/RUWE/IPD/VarFlag/NSS columns (ZERO RV/epoch!)
    gaia_cols = "Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,Gmag,BP-RP,RUWE,epsi,sepsi,IPDfmp,IPDgofha,VarFlag,NSS,QSO,Gal,Teff,logg,__Fe_H_"
    out["gaia_dr3_target_vizier"] = vizier_query(
        "I/355/gaiadr3",
        {"Source": t["gaia"], "-out": gaia_cols},
    )
    # Refine coords from Gaia DR3 VizieR if present
    g_ra, g_dec = ra, dec
    if out["gaia_dr3_target_vizier"].get("ok"):
        for tb in out["gaia_dr3_target_vizier"]["tables"]:
            for rw in tb["rows"]:
                if str(rw.get("Source", "")).strip() == t["gaia"]:
                    try:
                        g_ra = float(rw["RA_ICRS"])
                        g_dec = float(rw["DE_ICRS"])
                    except Exception:
                        pass

    cone_60 = {"-c": f"{g_ra:.7f} {g_dec:+.7f}", "-c.rs": "60", "-out.add": "_r"}
    cone_30 = {"-c": f"{g_ra:.7f} {g_dec:+.7f}", "-c.rs": "30", "-out.add": "_r"}
    cone_15 = {"-c": f"{g_ra:.7f} {g_dec:+.7f}", "-c.rs": "15", "-out.add": "_r"}

    out["gaia_dr3_neighbors_60arcsec"] = vizier_query(
        "I/355/gaiadr3",
        {**cone_60, "-out": "_r,Source,RA_ICRS,DE_ICRS,Plx,pmRA,pmDE,Gmag,BP-RP,RUWE,IPDfmp,VarFlag,NSS", "-sort": "_r"},
    )
    out["TIC82_60arcsec"] = vizier_query(
        "IV/39/tic82",
        {**cone_60, "-out": "_r,TIC,GAIA,2MASS,UCAC4,Tmag,Gmag,Kmag,Teff,Rad,Mass,Lum,r_Dist,d,Cont,Disp,m_TIC", "-sort": "_r"},
    )
    out["Huber2016_EPIC_30arcsec"] = vizier_query("J/ApJS/224/2/table5", cone_30)
    out["AllWISE_15arcsec"] = vizier_query("II/328/allwise", {**cone_15, "-out": "_r,AllWISE,W1mag,W2mag,W3mag,W4mag,Jmag,Hmag,Kmag,2M"})
    out["UCAC4_15arcsec"] = vizier_query("I/322A/out", {**cone_15, "-out": "_r,UCAC4,RAJ2000,DEJ2000,f.mag,pmRA,pmDE,2M"})
    return g_ra, g_dec, out


def scan_safe_local_caches():
    """Strictly C5/general local cache scan (NEVER touches C16/C17/C18 files!)."""
    id_pats = []
    for t in TARGETS:
        id_pats.append((t["key"], t["epic"]))
        id_pats.append((t["key"], t["tic"]))
        id_pats.append((t["key"], t["gaia"]))
        id_pats.append((t["key"], t["twomass"].lstrip("J")))

    res = {}
    # 1. C5 Planet Hunters Talk HTML cached in bib211 (strictly C5 only!)
    ph_c5 = "bib211/data/ph_DPH00019on_p1.html"
    if os.path.exists(ph_c5):
        txt = open(ph_c5, errors="replace").read()
        hits = {}
        for k, p in id_pats:
            if p in txt:
                snips = []
                for m in re.finditer(re.escape(p), txt):
                    s = max(0, m.start() - 180)
                    e = min(len(txt), m.end() + 220)
                    snips.append(re.sub(r"\s+", " ", txt[s:e]))
                hits[f"{k}:{p}"] = snips[:5]
        res["bib211_ph_DPH00019on_p1"] = {"bytes": len(txt), "hits": hits}

    # 2. Safe refs/ files (non-C16/17/18)
    for rf in (
        "refs/exo_tree.txt",
        "refs/sky_tree.txt",
        "refs/tess-archival-confirmations-2026.md",
        "refs/tess-novel-photometric-candidates-2026.md",
        "refs/tess-prior-candidate-statistical-validations-2026.md",
        "refs/tess-qlp-single-duo-transit-candidates-hendrik.md",
        "refs/tess-statistically-validated-novel-planets-2026.md",
    ):
        if os.path.exists(rf):
            txt = open(rf, errors="replace").read()
            hits = {f"{k}:{p}": txt.count(p) for k, p in id_pats if p in txt}
            res[rf] = {"bytes": len(txt), "hits": hits}
    return res


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Strictly C5/C6-only holdout-blind; zero C16/17/18; zero arxiv/MAST/ExoFOP/ESA-Gaia-TAP; zero RV/spectra/epochs/flux/pixels",
        "targets": {},
        "targets_resolved_coords": [],
        "safe_local_caches": scan_safe_local_caches(),
    }

    for t in TARGETS:
        print(f"=== [{t['key']}] C{t['camp']} EPIC {t['epic']} / TIC {t['tic']} ===", flush=True)
        ephem = compute_ephemeris(t)
        simbad = audit_simbad_target(t)
        ra = simbad.get("simbad_ra_deg", t["ra_approx"])
        dec = simbad.get("simbad_dec_deg", t["dec_approx"])
        g_ra, g_dec, static_viz = audit_vizier_static_id_and_gaia(t, ra, dec)

        # Collect SIMBAD aliases
        aliases = []
        ti = simbad.get("target_idents", {})
        if ti.get("ok"):
            aliases = [r["id"] for r in ti["rows"]]

        out["targets"][t["key"]] = {
            "meta": t,
            "resolved_ra_deg": g_ra,
            "resolved_dec_deg": g_dec,
            "ephemeris": ephem,
            "simbad": simbad,
            "vizier_static": static_viz,
        }
        out["targets_resolved_coords"].append({
            "key": t["key"],
            "group": t["group"],
            "camp": t["camp"],
            "epic": t["epic"],
            "tic": t["tic"],
            "gaia": t["gaia"],
            "twomass": t["twomass"],
            "ra": g_ra,
            "dec": g_dec,
            "simbad_aliases": aliases,
        })

        dl = simbad.get("direct_id_lookup", {})
        if dl.get("ok") and dl.get("rows"):
            r0 = dl["rows"][0]
            print(f"  SIMBAD: main_id={r0['main_id']} otype={r0['otype']} ({r0['otype_txt']}) sp={r0['sp_type']} nbref={r0['nbref']}", flush=True)
        else:
            print("  SIMBAD: NOT FOUND by direct ID", flush=True)
        tb = simbad.get("target_bibliography", {})
        if tb.get("ok"):
            print(f"  SIMBAD non-reserved refs: {tb['n_rows']}", flush=True)
        gv = static_viz.get("gaia_dr3_target_vizier", {})
        if gv.get("ok") and gv.get("tables"):
            rw = gv["tables"][0]["rows"][0]
            print(f"  Gaia DR3 (VizieR): G={rw.get('Gmag')} BP-RP={rw.get('BP-RP')} Plx={rw.get('Plx')} RUWE={rw.get('RUWE')} IPDfmp={rw.get('IPDfmp')} Var={rw.get('VarFlag')} NSS={rw.get('NSS')} Teff={rw.get('Teff')}", flush=True)
        tv = static_viz.get("TIC82_60arcsec", {})
        if tv.get("ok") and tv.get("tables"):
            for rw in tv["tables"][0]["rows"]:
                if rw.get("TIC") == t["tic"]:
                    print(f"  TIC v8.2: Tmag={rw.get('Tmag')} Teff={rw.get('Teff')} Rad={rw.get('Rad')} Mass={rw.get('Mass')} Cont={rw.get('Cont')} Disp={rw.get('Disp')}", flush=True)
                    break
        time.sleep(0.2)

    out_path = "bibk7/data/01_ephem_simbad_static_aliases.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
