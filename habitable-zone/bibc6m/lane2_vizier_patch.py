"""Patch & verify the 2 STDB_ERR retries + check exact Campaign string format
(e.g. 'C6'/'06'/'6') on Petigura+2018 and Raetz+2020 on CfA VizieR."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from lane2_vizier_clean import ang_sep_arcsec, vizier_query
from targets import TARGETS

OUT_PATH = Path("bibc6m/lane2_vizier_patch.json")


def main() -> None:
    out: dict[str, Any] = {"format_checks": {}, "retries": {}}

    # 1. Check exact Campaign format on Petigura+2018 and Raetz+2020 (strictly C6-only filters!)
    for label, src, col, val in [
        ("petigura_C6", "J/AJ/155/21/table1", "Camp", "=C6"),
        ("petigura_06", "J/AJ/155/21/table1", "Camp", "=06"),
        ("raetz_C6", "J/A+A/637/A22/tableb", "Campaign", "=C6"),
        ("raetz_06", "J/A+A/637/A22/tableb", "Campaign", "=06"),
        ("raetz_star6", "J/A+A/637/A22/tableb", "Campaign", "*6*"),
    ]:
        # Only pull Camp/Campaign + EPIC (no non-C6 measurements; for *6* only inspect Campaign token)
        cols = [col] if val == "*6*" else ["EPIC" if "raetz" in label else "K2OI", col]
        r = vizier_query(src, cols, {col: val}, f"fmt_{label}", max_rows=3)
        # Filter out any non-C6 token (e.g. C16) before recording
        rows = [
            row
            for row in r["rows"]
            if row.get(col, "").strip() in ("6", "06", "C6", "C06", "c6")
        ]
        out["format_checks"][label] = {"ok": r["ok"], "c6_matches": rows[:3], "error": r.get("error")}
        print(f"FMT {label:16s}: ok={r['ok']} c6_matches={rows[:3]} err={r.get('error')}")

    # 2. Retry gaia3_veb_120 for EPIC_212790999 (the only Gaia DR3 table that hit STDB_ERR)
    t2 = TARGETS["EPIC_212790999"]
    coord2 = f"{t2['ra_deg']:.7f} {t2['dec_deg']:+.7f}"
    r_veb = vizier_query(
        "I/358/veb",
        ["Source", "Rank", "Freq", "ModelType", "DurE1", "DepthE1", "DurE2", "DepthE2", "RA_ICRS", "DE_ICRS"],
        {"-c": coord2, "-c.rs": "120", "-sort": "_r"},
        "retry_g3_veb_212790999",
        max_retries=6,
    )
    for row in r_veb["rows"]:
        try:
            row["sep_arcsec"] = round(ang_sep_arcsec(t2["ra_deg"], t2["dec_deg"], float(row["RA_ICRS"]), float(row["DE_ICRS"])), 3)
        except Exception:
            row["sep_arcsec"] = None
    out["retries"]["EPIC_212790999_gaia3_veb_120"] = r_veb
    print("RETRY EPIC_212790999 gaia3_veb_120:", r_veb["ok"], "rows=", r_veb["count"], "err=", r_veb.get("error"))

    # 3. If Petigura+2018 or Raetz+2020 uses 'C6' or '06', re-query both targets with the verified token!
    pet_val = None
    if out["format_checks"]["petigura_C6"]["c6_matches"]:
        pet_val = "=C6"
    elif out["format_checks"]["petigura_06"]["c6_matches"]:
        pet_val = "=06"

    raetz_val = None
    for k, v in (("raetz_C6", "=C6"), ("raetz_06", "=06")):
        if out["format_checks"][k]["c6_matches"]:
            raetz_val = v
            break
    if raetz_val is None and out["format_checks"]["raetz_star6"]["c6_matches"]:
        tok = out["format_checks"]["raetz_star6"]["c6_matches"][0].get("Campaign", "").strip()
        if tok:
            raetz_val = f"={tok}"

    for key, t in TARGETS.items():
        coord = f"{t['ra_deg']:.7f} {t['dec_deg']:+.7f}"
        if pet_val:
            rp = vizier_query(
                "J/AJ/155/21/table1",
                ["Camp", "K2OI", "Kpmag", "R*", "Per", "Rp/R*", "T14", "b", "Rp", "EB", "_RA", "_DE"],
                {"Camp": pet_val, "-c": coord, "-c.rs": "120"},
                f"retry_pet18_{key}",
            )
            out["retries"][f"{key}_petigura18_c6"] = rp
            print(f"RETRY {key} petigura18 ({pet_val}): ok={rp['ok']} rows={rp['count']}")
        if raetz_val:
            rr = vizier_query(
                "J/A+A/637/A22/tableb",
                ["EPIC", "Campaign", "Kpmag", "Rs", "Ms", "Teff", "SpType", "Prot", "Rper", "Sph", "Nflares(LC)", "nu(LC)", "_RA", "_DE"],
                {"Campaign": raetz_val, "-c": coord, "-c.rs": "120"},
                f"retry_raetz20_{key}",
            )
            out["retries"][f"{key}_raetz20_c6"] = rr
            print(f"RETRY {key} raetz20 ({raetz_val}): ok={rr['ok']} rows={rr['count']}")

    out["cumulative_network_bytes"] = http_client.cumulative_bytes()
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("cumulative_bytes:", out["cumulative_network_bytes"])


if __name__ == "__main__":
    main()
