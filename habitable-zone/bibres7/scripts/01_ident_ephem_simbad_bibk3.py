#!/usr/bin/env python3
"""
Step 1: Load 7 target coordinates/IDs from ./k2/design/reseed/sample.csv,
compute strictly C5 & C18 ephemerides/harmonics (NO C16 projections),
reuse ./bibk3 read-only for EPIC 211642289 (recording source hashes),
and perform SIMBAD TAP resolution (aliases, hierarchies, 180" cones,
two-step C16-scrubbed bibliography) for all 7 targets + positive controls.

Strict compliance:
- Single-threaded, no bytecode (PYTHONDONTWRITEBYTECODE=1 python3 -B)
- Writes strictly inside ./bibres7
- Zero arxiv.org, ESA TAP, MAST, ExoFOP; strictly C16-blind
"""
import csv
import hashlib
import json
import os
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibres7/data", exist_ok=True)
os.makedirs("bibres7/reports", exist_ok=True)

BLOCKED_HOSTS = ("arxiv.org", "gea.esac.esa.int", "mast.stsci.edu", "exofop.ipac.caltech.edu")
BJD_OFFSET = 2454833.0
BTJD_OFFSET = 2457000.0
# Strictly C5 & C18 windows only; C16 window (~3255..3355 BKJD) strictly excluded!
C5_WIN = (2304.0, 2384.0)
C18_WIN = (3416.0, 3473.0)

C16_BIBCODES = {
    "2018AJ....156...78Y",  # Yu+2018 K2 C16
}
C16_TEXT_RE = re.compile(
    r"\b(?:C16|Campaign\s*16|GO16\d{3}|C5\s*[-–]\s*C16|C16\s*[-–]\s*C18)\b",
    re.IGNORECASE,
)

TARGET_SPECS = [
    {
        "key": "P1_211642289",
        "priority": "first_priority",
        "epic": "211642289",
        "period_d": 26.8262464563,
        "t0_bkjd": 2319.64030305,
        "alt_lead": {"period_d": 27.17295, "t0_bkjd": 2346.81365, "note": "earlier C5/C18 lead sharing first C5 event ~2319.6403-2319.6407; audited in bibk3"},
    },
    {
        "key": "P2_212173098",
        "priority": "first_priority",
        "epic": "212173098",
        "period_d": 34.2914371778,
        "t0_bkjd": 2332.47587379,
    },
    {
        "key": "P3_211828146",
        "priority": "first_priority",
        "epic": "211828146",
        "period_d": 20.0787972878,
        "t0_bkjd": 2324.53548492,
    },
    {
        "key": "S1_211616041",
        "priority": "secondary",
        "epic": "211616041",
        "period_d": 62.25268,
        "t0_bkjd": 2316.48705,
    },
    {
        "key": "S2_211616135",
        "priority": "secondary",
        "epic": "211616135",
        "period_d": 29.77736,
        "t0_bkjd": 2337.37442,
    },
    {
        "key": "S3_211757404",
        "priority": "secondary",
        "epic": "211757404",
        "period_d": 26.69984,
        "t0_bkjd": 2342.17856,
    },
    {
        "key": "S4_211886612",
        "priority": "secondary",
        "epic": "211886612",
        "period_d": 36.060,
        "t0_bkjd": None,
        "notes": "Especially flag rotation, cluster member, and binary evidence (Rebull+17, Douglas+17, Rampalli+21, etc.)",
    },
]

POSITIVE_CONTROLS = [
    {
        "key": "CTRL1_211916756_K2_95b",
        "role": "positive_control_C5_planet_praesepe",
        "epic": "211916756",
        "tic": "175262756",
        "gaia": "661010005320092672",
        "twomass": "2MASS J08433979+1857415",
        "ra": 130.9157,
        "dec": 18.9614,
        "period_d": 10.1351,
        "t0_bkjd": None,
        "purpose": "Verify positive recovery of known C5 Praesepe M-dwarf planet K2-95b across SIMBAD, Pope+16, Kruse+19, Zink+20, Zink+21(CAMP=5), HU+20(Camp=5), Mann+17, Rizzuto+17, Rebull+17, Douglas+17, Rampalli+21",
    },
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_sample_rows():
    needed = {s["epic"] for s in TARGET_SPECS}
    rows = {}
    with open("k2/design/reseed/sample.csv", newline="") as f:
        reader = csv.DictReader(f)
        for r in reader:
            if r["epic"] in needed:
                rows[r["epic"]] = {
                    "epic": r["epic"],
                    "tid": r["tid"],
                    "gaia": r["source_id"],
                    "tm_name": r["tm_name"],
                    "ra": float(r["ra"]),
                    "dec": float(r["dec"]),
                    "pmra": float(r["pmra"]),
                    "pmdec": float(r["pmdec"]),
                    "teff": float(r["t"]),
                    "rstar": float(r["r"]),
                    "mstar": float(r["mass"]),
                    "mag": float(r["mag"]),
                    "nearest_arcsec": float(r["nearest"]),
                    "ruwe_sample": float(r["ruwe"]),
                    "ipd_sample": float(r["ipd"]),
                    "plx": float(r["plx"]),
                    "eplx": float(r["eplx"]),
                    "route": r["route"],
                }
    return rows


def compute_ephemeris(period_d, t0_bkjd):
    aliases = {f"P/{k}": round(period_d / k, 6) for k in (1, 2, 3, 4, 5, 6)}
    aliases.update({f"{k}P": round(period_d * k, 6) for k in (2, 3)})
    res = {
        "period_d": period_d,
        "t0_bkjd": t0_bkjd,
        "period_aliases_d": aliases,
        "note": "Strictly C5 & C18 epochs only; C16 projections omitted.",
    }
    if t0_bkjd is None:
        return res

    def epochs_in(win):
        eps = []
        n0 = int((win[0] - t0_bkjd) // period_d) - 1
        n1 = int((win[1] - t0_bkjd) // period_d) + 2
        for n in range(n0, n1 + 1):
            e = t0_bkjd + n * period_d
            if win[0] <= e <= win[1]:
                eps.append(round(e, 5))
        return eps

    c5 = epochs_in(C5_WIN)
    c18 = epochs_in(C18_WIN)
    both = c5 + c18

    # Intermediate P/2 epochs in C5 & C18 only
    p_half_c5 = []
    for n in range(-10, 11):
        e = t0_bkjd + (n + 0.5) * period_d
        if C5_WIN[0] <= e <= C5_WIN[1]:
            p_half_c5.append(round(e, 5))
    p_half_c18 = []
    nc18 = round((C18_WIN[0] - t0_bkjd) / period_d)
    for n in range(nc18 - 3, nc18 + 6):
        e = t0_bkjd + (n + 0.5) * period_d
        if C18_WIN[0] <= e <= C18_WIN[1]:
            p_half_c18.append(round(e, 5))

    res.update({
        "c5_epochs_bkjd": c5,
        "c18_epochs_bkjd": c18,
        "c5_c18_epochs_bjd_tdb": [round(e + BJD_OFFSET, 5) for e in both],
        "c5_c18_epochs_btjd": [round(e + BJD_OFFSET - BTJD_OFFSET, 5) for e in both],
        "p_half_c5_intermediate_bkjd": p_half_c5,
        "p_half_c18_intermediate_bkjd": p_half_c18,
    })
    return res


def is_c16_ref(bibcode, title):
    if bibcode and bibcode.strip() in C16_BIBCODES:
        return True
    t = title or ""
    if C16_TEXT_RE.search(t) and not re.search(r"\bC5\b|\bC18\b|Campaign\s*5|Campaign\s*18", t, re.I):
        return True
    return False


def fetch_json(url, data=None, timeout=30):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return {"ok": False, "error": f"BLOCKED by policy: {url}"}
    headers = {"User-Agent": "bibres7-audit/1.0 (c16-blind; metadata-only)"}
    if data is not None:
        req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode("utf-8"), headers=headers)
    else:
        req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read().decode("utf-8", errors="replace")
            return {"ok": True, "status": resp.getcode(), "data": json.loads(raw)}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def simbad_tap(adql):
    endpoints = (
        "https://simbad.harvard.edu/simbad/sim-tap/sync",
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
    )
    last = None
    for ep in endpoints:
        res = fetch_json(ep, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}, timeout=35)
        if res.get("ok"):
            d = res["data"]
            cols = [c["name"] for c in d.get("metadata", [])]
            rows = [dict(zip(cols, r)) for r in d.get("data", [])]
            return {"ok": True, "endpoint": ep, "n_rows": len(rows), "rows": rows}
        last = {"ok": False, "endpoint": ep, "error": res.get("error")}
    return last or {"ok": False, "error": "SIMBAD TAP failed"}


def audit_simbad(epic, tic, gaia, tm_name, ra, dec):
    out = {}
    tm_clean = tm_name if tm_name.startswith("2MASS ") else f"2MASS {tm_name}"
    id_terms = [f"EPIC {epic}", f"TIC {tic}", f"Gaia DR3 {gaia}", f"Gaia DR2 {gaia}", tm_clean]
    in_clause = ", ".join(f"'{x}'" for x in id_terms)
    out["direct_id_lookup"] = simbad_tap(
        f"""
        SELECT b.oid, b.main_id, b.otype, b.otype_txt, b.ra, b.dec, b.pmra, b.pmdec,
               b.plx_value, b.sp_type, b.nbref, i.id AS matched_id
        FROM ident AS i
        JOIN basic AS b ON i.oidref = b.oid
        WHERE i.id IN ({in_clause})
        """
    )

    out["cone_180arcsec"] = simbad_tap(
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
    out["neighbor_oids_count"] = len(neighbor_oids)

    if target_oids:
        oid_list = ", ".join(str(x) for x in sorted(target_oids))
        out["target_idents"] = simbad_tap(
            f"SELECT oidref, id FROM ident WHERE oidref IN ({oid_list}) ORDER BY oidref, id"
        )
        out["target_hierarchy"] = simbad_tap(
            f"""
            SELECT h.parent, bp.main_id AS parent_id, bp.otype AS parent_otype,
                   h.child, bc.main_id AS child_id, bc.otype AS child_otype
            FROM h_link AS h
            JOIN basic AS bp ON h.parent = bp.oid
            JOIN basic AS bc ON h.child = bc.oid
            WHERE h.parent IN ({oid_list}) OR h.child IN ({oid_list})
            """
        )
        # Two-step bibliography (avoids slow 3-way join on SIMBAD!)
        hr = simbad_tap(f"SELECT oidref, oidbibref FROM has_ref WHERE oidref IN ({oid_list})")
        if hr.get("ok") and hr["rows"]:
            oidbibs = sorted({str(r["oidbibref"]) for r in hr["rows"] if r.get("oidbibref") is not None})
            ref_res = simbad_tap(
                f"SELECT oidbib, bibcode, title FROM ref WHERE oidbib IN ({','.join(oidbibs)}) ORDER BY bibcode DESC"
            )
            if ref_res.get("ok"):
                clean = [r for r in ref_res["rows"] if not is_c16_ref(r.get("bibcode"), r.get("title"))]
                scrubbed_n = len(ref_res["rows"]) - len(clean)
                out["target_bibliography"] = {
                    "ok": True,
                    "n_refs": len(clean),
                    "n_c16_scrubbed": scrubbed_n,
                    "refs": clean,
                }
            else:
                out["target_bibliography"] = ref_res
        else:
            out["target_bibliography"] = {"ok": True, "n_refs": 0, "n_c16_scrubbed": 0, "refs": []}
    else:
        out["target_bibliography"] = {"ok": True, "n_refs": 0, "n_c16_scrubbed": 0, "refs": []}

    return out


def extract_bibk3_reuse():
    """Read-only reuse of bibk3 receipts for EPIC 211642289 (never editing bibk3!)."""
    reused = {"source_dir": "bibk3", "read_only": True, "source_hashes_sha256": {}, "epic_211642289_receipts": {}}
    files = [
        "bibk3/reports/audit_summary.json",
        "bibk3/data/01_ident_ephem_simbad_local.json",
        "bibk3/data/02_gaia_vsx_eb_rot_neighbors.json",
        "bibk3/data/03_vizier_k2_c5_c18_surveys.json",
        "bibk3/data/04_citizensci_zenodo_k2ojos_bib.json",
        "bibk3/data/05_targeted_verify_and_deep_audit.json",
    ]
    for fp in files:
        if os.path.exists(fp):
            reused["source_hashes_sha256"][fp] = sha256_file(fp)
    if os.path.exists("bibk3/reports/audit_summary.json"):
        s = json.load(open("bibk3/reports/audit_summary.json"))
        reused["epic_211642289_receipts"]["audit_summary"] = s.get("targets", {}).get("T4_211642289")
    if os.path.exists("bibk3/data/03_vizier_k2_c5_c18_surveys.json"):
        d3 = json.load(open("bibk3/data/03_vizier_k2_c5_c18_surveys.json"))
        t4 = d3.get("targets", {}).get("T4_211642289", {})
        hits = {
            k: v.get("total_non_c16_rows", 0)
            for k, v in t4.get("targeted_catalogs", {}).items()
            if v.get("total_non_c16_rows", 0) > 0
        }
        reused["epic_211642289_receipts"]["bibk3_step3_nonzero_hits"] = hits
    if os.path.exists("bibk3/data/05_targeted_verify_and_deep_audit.json"):
        d5 = json.load(open("bibk3/data/05_targeted_verify_and_deep_audit.json"))
        reused["epic_211642289_receipts"]["exominer_pp"] = d5.get("exominer_pp_tces", {}).get("T4_211642289")
        reused["epic_211642289_receipts"]["neighbors_30arcsec"] = (
            d5.get("local_deep_summary", {}).get("neighbors_and_ztf_30arcsec", {}).get("T4_211642289")
        )
    return reused


def main():
    sample = load_sample_rows()
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "C16-blind, metadata-only, no arxiv.org/ESA TAP/MAST/ExoFOP, single-threaded, relative paths only",
        "sample_csv_sha256": sha256_file("k2/design/reseed/sample.csv"),
        "bibk3_reuse": extract_bibk3_reuse(),
        "targets": {},
        "positive_controls": {},
    }

    for spec in TARGET_SPECS:
        epic = spec["epic"]
        row = sample[epic]
        ephem = compute_ephemeris(spec["period_d"], spec["t0_bkjd"])
        alt_ephem = None
        if "alt_lead" in spec:
            alt_ephem = compute_ephemeris(spec["alt_lead"]["period_d"], spec["alt_lead"]["t0_bkjd"])
            alt_ephem["note_alt"] = spec["alt_lead"]["note"]

        print(f"=== [{spec['key']}] EPIC {epic} / TIC {row['tid']} ({spec['priority']}) ===", flush=True)
        simbad = audit_simbad(epic, row["tid"], row["gaia"], row["tm_name"], row["ra"], row["dec"])
        out["targets"][spec["key"]] = {
            "spec": spec,
            "sample": row,
            "ephemeris": ephem,
            "alt_lead_ephemeris": alt_ephem,
            "simbad": simbad,
        }
        print(f"  Ephem C5={ephem.get('c5_epochs_bkjd')} C18={ephem.get('c18_epochs_bkjd')} P/2={ephem['period_aliases_d']['P/2']}", flush=True)
        dl = simbad["direct_id_lookup"]
        if dl.get("ok") and dl["rows"]:
            r0 = dl["rows"][0]
            print(f"  SIMBAD: main_id={r0['main_id']} otype={r0['otype']} ({r0['otype_txt']}) sp={r0['sp_type']} nbref={r0['nbref']}", flush=True)
        else:
            print(f"  SIMBAD: NOT IN SIMBAD (cone_180={simbad['cone_180arcsec'].get('n_rows')})", flush=True)
        ti = simbad.get("target_idents", {})
        if ti.get("ok"):
            print(f"  SIMBAD idents ({ti['n_rows']}): {[r['id'] for r in ti['rows'][:15]]}", flush=True)
        tb = simbad.get("target_bibliography", {})
        if tb.get("ok") and tb.get("n_refs", 0) > 0:
            print(f"  SIMBAD bib: {tb['n_refs']} non-C16 refs (scrubbed={tb.get('n_c16_scrubbed',0)})", flush=True)
            for b in tb["refs"][:10]:
                print(f"    {b['bibcode']} | {(b['title'] or '')[:95]}", flush=True)

    for pc in POSITIVE_CONTROLS:
        print(f"=== [POSITIVE CONTROL {pc['key']}] EPIC {pc['epic']} ===", flush=True)
        simbad = audit_simbad(pc["epic"], pc["tic"], pc["gaia"], pc["twomass"], pc["ra"], pc["dec"])
        out["positive_controls"][pc["key"]] = {"spec": pc, "simbad": simbad}
        dl = simbad["direct_id_lookup"]
        tb = simbad["target_bibliography"]
        r0 = dl["rows"][0] if (dl.get("ok") and dl["rows"]) else {}
        print(f"  SIMBAD CTRL: main_id={r0.get('main_id')} otype={r0.get('otype')} non-C16 refs={tb.get('n_refs')}", flush=True)

    out_path = "bibres7/data/01_ident_ephem_simbad_bibk3.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
