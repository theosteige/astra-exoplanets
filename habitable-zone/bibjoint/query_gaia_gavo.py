#!/usr/bin/env python3
"""Query GAVO DC TAP (https://dc.g-vo.org/tap/sync, gaia.dr3lite) for static
Gaia DR3 astrometry (RUWE, excess noise, IPD, RV), close neighbors <=30 arcsec
(K2 aperture crowding/blends), and co-moving wide-companion candidates <=10 arcmin.
Avoids ESA TAP, VizieR Harvard, MAST, ExoFOP, NEA, OpenAlex, arxiv.org.
"""
import csv
import io
import json
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

GAVO_TAP = "https://dc.g-vo.org/tap/sync"

TARGETS = [
    {"label": "EPIC_211510580", "source_id": 651099797781625728, "ra": 126.434784, "dec": 13.288138, "plx": 10.0292, "pmra": -6.359, "pmdec": 3.165},
    {"label": "EPIC_210933299", "source_id": 63975088358948864, "ra": 56.737877, "dec": 21.916948, "plx": 10.7786, "pmra": -10.574, "pmdec": -71.302},
    {"label": "GJ_393", "source_id": 3855208897392952192, "ra": 157.231461, "dec": 0.841006, "plx": 142.0951, "pmra": -602.992, "pmdec": -731.882},
]


def tap_csv(adql: str) -> list[dict]:
    data = urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "QUERY": adql,
    }).encode("utf-8")
    req = urllib.request.Request(GAVO_TAP, data=data, headers={"User-Agent": "bibjoint-metadata-audit/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        txt = resp.read().decode("utf-8")
    return list(csv.DictReader(io.StringIO(txt)))


def main() -> None:
    out = {"queried_utc": datetime.now(timezone.utc).isoformat(), "endpoint": GAVO_TAP, "targets": {}}
    sids = ", ".join(str(t["source_id"]) for t in TARGETS)

    q_self = f"""
    SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
           ruwe, astrometric_excess_noise, phot_bp_rp_excess_factor,
           phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag,
           radial_velocity, radial_velocity_error, visibility_periods_used
    FROM gaia.dr3lite
    WHERE source_id IN ({sids})
    """
    self_list = tap_csv(q_self)
    self_rows = {int(r["source_id"]): r for r in self_list}

    for t in TARGETS:
        sid = t["source_id"]
        q_close = f"""
        SELECT source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe,
               DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {t['ra']}, {t['dec']})) * 3600.0 AS sep_arcsec
        FROM gaia.dr3lite
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {t['ra']}, {t['dec']}, 0.0083333))
        ORDER BY sep_arcsec ASC
        """
        close_nbrs = tap_csv(q_close)

        plx_lo = t["plx"] * 0.75
        plx_hi = t["plx"] * 1.25
        q_comov = f"""
        SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, ruwe,
               DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {t['ra']}, {t['dec']})) * 3600.0 AS sep_arcsec
        FROM gaia.dr3lite
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {t['ra']}, {t['dec']}, 0.16667))
          AND source_id != {sid}
          AND parallax BETWEEN {plx_lo} AND {plx_hi}
        ORDER BY sep_arcsec ASC
        """
        comov = tap_csv(q_comov)

        s = self_rows.get(sid, {})
        g0 = float(s["phot_g_mean_mag"]) if s.get("phot_g_mean_mag") else 0.0
        for n in close_nbrs:
            if n.get("phot_g_mean_mag"):
                n["delta_G"] = round(float(n["phot_g_mean_mag"]) - g0, 3)

        # Compute PM difference for parallax-matched neighbors
        comov_filtered = []
        for c in comov:
            try:
                dpm = ((float(c["pmra"]) - t["pmra"]) ** 2 + (float(c["pmdec"]) - t["pmdec"]) ** 2) ** 0.5
                c["delta_pm_mas_yr"] = round(dpm, 3)
            except Exception:
                c["delta_pm_mas_yr"] = None
            comov_filtered.append(c)

        out["targets"][t["label"]] = {
            "gaia_dr3_self": s,
            "neighbors_30arcsec": close_nbrs,
            "parallax_matched_10arcmin": comov_filtered,
        }
        print(f"=== {t['label']} (Gaia DR3 {sid}) ===")
        print(f"  G={s.get('phot_g_mean_mag')} RUWE={s.get('ruwe')} plx={s.get('parallax')} pm=({s.get('pmra')},{s.get('pmdec')}) rv={s.get('radial_velocity')}")
        print(f"  Neighbors <=30\": {len(close_nbrs)-1} other sources:")
        for n in close_nbrs:
            if int(n["source_id"]) != sid:
                print(f"    sep={float(n['sep_arcsec']):.2f}\" G={n['phot_g_mean_mag']} (dG={n.get('delta_G')}) plx={n['parallax']} pm=({n['pmra']},{n['pmdec']}) ruwe={n['ruwe']}")
        print(f"  Parallax-matched within 10': {len(comov_filtered)}")
        for c in comov_filtered[:5]:
            print(f"    sep={float(c['sep_arcsec']):.1f}\" G={c['phot_g_mean_mag']} plx={c['parallax']} dPM={c['delta_pm_mas_yr']} mas/yr")

    out_path = Path("bibjoint/receipts/gaia_dr3_gavo.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
