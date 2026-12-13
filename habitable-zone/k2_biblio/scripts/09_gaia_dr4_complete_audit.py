#!/usr/bin/env python3
"""
09_gaia_dr4_complete_audit.py
STRICT ALLOWLIST ESA Gaia TAP audit for Gaia DR4 and Gaia DR3 catalog summary tables ONLY:
  - Source summary rows (astrometry, mean photometry, variability/NSS flags only)
  - Explicit allowlist of variability classification, eclipsing binary, planetary transit,
    rotation, flare, short-timescale, compact-companion, exoplanet-candidate, and NSS
    orbit/multiplicity catalog tables ONLY.

STRICT POLICY: ZERO epoch photometry, ZERO CCD/transit observation times, ZERO flux,
ZERO light curves, ZERO spectra, ZERO RV time series.
"""

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

TARGET_SID = 3623596635563322112
ALL_SIDS = [3623596635563322112, 3623596631267533952, 3623599590500822016]
SID_CSV = ",".join(str(x) for x in ALL_SIDS)

EP = "https://gea.esac.esa.int/tap-server/tap/sync"
OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}

# Explicit allowlist of strictly catalog/classification/orbit summary tables (NO time series / NO CCD obs!)
ALLOWLIST_TABLES = [
    # Gaia DR4 (December 2026 release)
    "gaiadr4.gaia_exoplanet_candidates",
    "gaiadr4.vari_summary",
    "gaiadr4.vari_classifier_result",
    "gaiadr4.vari_eclipsing_binary",
    "gaiadr4.vari_planetary_transit",
    "gaiadr4.vari_rotation_modulation",
    "gaiadr4.vari_short_timescale",
    "gaiadr4.vari_flaring_star",
    "gaiadr4.vari_compact_companion",
    "gaiadr4.vari_long_period_variable",
    "gaiadr4.vari_ms_oscillator",
    "gaiadr4.vari_pms_oscillator",
    "gaiadr4.vari_rrlyrae",
    "gaiadr4.vari_cepheid",
    "gaiadr4.vari_yso",
    "gaiadr4.vari_unsupervised",
    "gaiadr4.vari_rad_vel_statistics",
    "gaiadr4.nss_two_body_orbit",
    "gaiadr4.nss_acceleration_astro",
    "gaiadr4.nss_acceleration_astro_supp",
    "gaiadr4.nss_non_linear_spectro",
    "gaiadr4.nss_multiple_orbits",
    "gaiadr4.nss_multiplicity",
    "gaiadr4.nss_masses",
    "gaiadr4.nss_resolved_pair",
    # Gaia DR3
    "gaiadr3.vari_summary",
    "gaiadr3.vari_classifier_result",
    "gaiadr3.vari_eclipsing_binary",
    "gaiadr3.vari_planetary_transit",
    "gaiadr3.vari_rotation_modulation",
    "gaiadr3.vari_short_timescale",
    "gaiadr3.vari_compact_companion",
    "gaiadr3.vari_long_period_variable",
    "gaiadr3.vari_ms_oscillator",
    "gaiadr3.nss_two_body_orbit",
    "gaiadr3.nss_acceleration_astro",
    "gaiadr3.nss_non_linear_spectro",
    "gaiadr3.nss_vim_fl",
    "gaiadr3.binary_masses",
]


def tap_query(adql: str, timeout: int = 45, retries: int = 5):
    last_err = None
    for i in range(retries):
        try:
            payload = urllib.parse.urlencode({
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "json",
                "QUERY": adql,
            }).encode()
            req = urllib.request.Request(
                EP, data=payload,
                headers={**HEADERS, "Content-Type": "application/x-www-form-urlencoded"},
            )
            with urllib.request.urlopen(req, timeout=timeout) as r:
                d = json.loads(r.read().decode("utf-8", errors="replace"))
            cols = [c["name"] for c in d.get("metadata", [])]
            return [dict(zip(cols, row)) for row in d.get("data", [])]
        except urllib.error.HTTPError as e:
            body = ""
            try:
                body = e.read().decode("utf-8", errors="replace")[:250]
            except Exception:
                pass
            last_err = f"HTTP {e.code}: {body}"
            if e.code == 400:
                raise RuntimeError(last_err)
            time.sleep(2.0 * (i + 1))
        except Exception as e:
            last_err = str(e)
            time.sleep(2.0 * (i + 1))
    raise RuntimeError(last_err)


def main():
    out = {"target_sid": TARGET_SID, "checked_sids": ALL_SIDS, "gaia_source_summary": {}, "tables": {}}

    # 1. Source catalog summary metadata only
    for sc in ["gaiadr4", "gaiadr3"]:
        try:
            rows = tap_query(f"SELECT * FROM {sc}.gaia_source WHERE source_id IN ({SID_CSV})")
            slim = []
            for r in rows:
                slim.append({
                    k: r.get(k) for k in [
                        "source_id", "designation", "ref_epoch", "ra", "dec",
                        "parallax", "parallax_error", "pmra", "pmdec", "ruwe",
                        "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
                        "phot_variable_flag", "non_single_star", "in_vari_summary",
                        "has_epoch_photometry", "has_rvs", "duplicated_source",
                        "astrometric_excess_noise", "astrometric_excess_noise_sig",
                        "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude",
                        "radial_velocity", "radial_velocity_error",
                    ] if k in r
                })
            out["gaia_source_summary"][sc] = slim
            print(f"[{sc}.gaia_source] {len(slim)} rows:")
            for s in slim:
                print(" ", json.dumps(s))
        except Exception as e:
            out["gaia_source_summary"][sc] = {"error": str(e)}
            print(f"[{sc}.gaia_source] ERR: {e}")

    # 2. Check existing table names once so we only query tables that exist
    avail = {
        r["table_name"]
        for r in tap_query("SELECT table_name FROM TAP_SCHEMA.tables WHERE schema_name IN ('gaiadr4','gaiadr3')")
    }

    print(f"\n=== Auditing {len(ALLOWLIST_TABLES)} allowlisted Gaia DR4 & DR3 vari/NSS/exoplanet tables ===")
    for fq in ALLOWLIST_TABLES:
        if fq not in avail and fq.split(".")[-1] not in avail:
            out["tables"][fq] = {"status": "table_not_present"}
            print(f"  N/A {fq}")
            continue
        time.sleep(0.4)
        try:
            rows = tap_query(f"SELECT * FROM {fq} WHERE source_id IN ({SID_CSV})", timeout=45, retries=5)
            out["tables"][fq] = {"status": "ok", "count": len(rows), "rows": rows}
            if rows:
                print(f"  *** HIT in {fq}: {len(rows)} rows! ***")
                for r in rows:
                    print(f"      -> {json.dumps(r)[:350]}")
            else:
                print(f"  0   {fq}")
        except Exception as e:
            out["tables"][fq] = {"status": "err", "error": str(e)}
            print(f"  ERR {fq}: {str(e)[:120]}")

    (OUT_DIR / "gaia_dr4_dr3_complete_audit.json").write_text(json.dumps(out, indent=2))
    print("\nSaved gaia_dr4_dr3_complete_audit.json")


if __name__ == "__main__":
    main()
