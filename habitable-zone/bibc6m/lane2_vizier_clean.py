"""Lane 2 (Clean/Verified): Retry-hardened CfA VizieR static & C6-only queries.

Fixes both issues caught during diagnostics:
1. Detects CfA VizieR intermittent Postgres backend errors (`STDB_ERR` / `Error=` /
   `Content-Type: application/x-votable+xml`) and retries with backoff (never
   misclassifies backend errors as rows or clean zeros).
2. Uses verified CfA VizieR exact-equality filter syntax (`=6` / `6..6`) for all
   multicampaign K2 catalogs and verifies each K2 C6 table with a coordinate-free
   positive-control row check (`-out.max=1`) so every 0-row result is a proven
   non-detection rather than a syntax failure.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import TARGETS, is_forbidden_column

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
OUT_PATH = Path("bibc6m/lane2_vizier_clean.json")
C6_EPIC_RANGE = "212235321..212885935"


def _assert_allowlist_safe(cols: list[str]) -> None:
    for c in cols:
        if is_forbidden_column(c):
            raise ValueError(f"Refusing forbidden column in allowlist: {c}")


def _is_backend_error(text: str) -> str | None:
    if "STDB_ERR" in text or "#INFO\tError=" in text or "Content-Type: application/x-votable+xml" in text:
        for line in text.splitlines():
            if "Error=" in line:
                return line.strip()
        return "VizieR backend error (VOTable fallback / STDB_ERR)"
    return None


def parse_tsv(text: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    header: list[str] | None = None
    seen_dashes = False
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split("\t")]
        if header is None:
            header = parts
            continue
        if not seen_dashes:
            if all(set(p) <= {"-", " "} for p in parts if p):
                seen_dashes = True
            continue
        if len(parts) < len(header):
            parts += [""] * (len(header) - len(parts))
        rows.append(dict(zip(header, parts)))
    return rows


def vizier_query(
    source: str,
    cols: list[str],
    extra_params: dict[str, str],
    note: str,
    max_rows: int = 200,
    max_retries: int = 5,
) -> dict[str, Any]:
    _assert_allowlist_safe(cols)
    params: dict[str, str] = {
        "-source": source,
        "-out": ",".join(cols),
        "-out.max": str(max_rows),
    }
    params.update(extra_params)

    last_err = None
    for attempt in range(max_retries):
        try:
            r = http_client.get(VIZIER_ASU, params=params, note=f"{note}_a{attempt}")
        except Exception as exc:
            last_err = repr(exc)
            time.sleep(2.0 * (attempt + 1))
            continue
        if r.status_code != 200:
            last_err = f"HTTP {r.status_code}"
            time.sleep(2.0 * (attempt + 1))
            continue
        berr = _is_backend_error(r.text)
        if berr is not None:
            last_err = berr
            time.sleep(2.5 * (attempt + 1))
            continue
        rows = parse_tsv(r.text)
        return {
            "source": source,
            "ok": True,
            "attempts": attempt + 1,
            "cols": cols,
            "filter_params": extra_params,
            "count": len(rows),
            "rows": rows,
        }

    return {
        "source": source,
        "ok": False,
        "attempts": max_retries,
        "cols": cols,
        "filter_params": extra_params,
        "count": 0,
        "rows": [],
        "error": last_err,
    }


def ang_sep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    d2r = math.pi / 180.0
    dra = (ra2 - ra1) * math.cos(0.5 * (dec1 + dec2) * d2r)
    ddec = dec2 - dec1
    return math.hypot(dra, ddec) * 3600.0


def run() -> None:
    out: dict[str, Any] = {
        "endpoint": VIZIER_ASU,
        "positive_controls": {},
        "targets": {},
    }

    # Step 1: Coordinate-free positive-control verification of C6 server-side filters
    controls = [
        ("kruse19_t7_c6", "J/ApJS/244/11/table7", ["EPIC", "C", "Per"], {"C": "=6"}),
        ("kruse19_t9_c6", "J/ApJS/244/11/table9", ["EPIC", "C", "Per"], {"C": "=6"}),
        ("zink21_t1_c6", "J/AJ/162/259/table1", ["EPIC", "CAMP", "Per"], {"CAMP": "=6"}),
        ("petigura18_t1_c6", "J/AJ/155/21/table1", ["Camp", "K2OI", "Per"], {"Camp": "=6"}),
        ("raetz20_c6", "J/A+A/637/A22/tableb", ["EPIC", "Campaign", "Prot"], {"Campaign": "=6"}),
        ("barros16_t3_c6", "J/A+A/594/A100/table3", ["Epic", "Per"], {"Epic": C6_EPIC_RANGE}),
        ("barros16_t5_c6", "J/A+A/594/A100/table5", ["Epic", "Per"], {"Epic": C6_EPIC_RANGE}),
        ("mayo18_c6", "J/AJ/155/136/Planets", ["EPIC", "Per"], {"EPIC": C6_EPIC_RANGE}),
        ("dressing17_c6", "J/AJ/154/207/table3", ["EPIC", "K2OI", "Per-K2SFF"], {"EPIC": C6_EPIC_RANGE}),
        ("paudel18_c6", "J/ApJ/858/55/targets", ["EPIC", "Cam", "Nfl"], {"Cam": "=6"}),
        ("armstrong17_c6", "J/MNRAS/465/2634/table3", ["K2", "theta1"], {"K2": C6_EPIC_RANGE}),
    ]
    print("=== POSITIVE CONTROLS (C6 server-side filter verification) ===")
    for cname, src, cols, filt in controls:
        res = vizier_query(src, cols, filt, f"ctrl_{cname}", max_rows=1)
        out["positive_controls"][cname] = res
        sample = res["rows"][0] if res["rows"] else None
        print(f"  {cname:18s}: ok={res['ok']} rows={res['count']} sample={sample} err={res.get('error')}")

    # Step 2: Target queries (strictly static allowlisted columns + server-side C6 filters)
    for key, t in TARGETS.items():
        ra = t["ra_deg"]
        dec = t["dec_deg"]
        epic = t["epic"]
        coord = f"{ra:.7f} {dec:+.7f}"
        res: dict[str, Any] = {}

        # A. Static astrometry / photometry / multiplicity / neighbors
        res["epic_by_2mass"] = vizier_query(
            "IV/34/epic",
            ["ID", "RAJ2000", "DEJ2000", "UCAC4", "2MASS", "OType", "Kpmag", "Jmag", "Hmag", "Ksmag", "Prox"],
            {"2MASS": t["twomass"].lstrip("J")},
            f"epic_2m_{epic}",
        )
        res["gaiadr3_cone60"] = vizier_query(
            "I/355/gaiadr3",
            ["Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "pmRA", "pmDE",
             "RUWE", "Gmag", "BPmag", "RPmag", "BP-RP", "NSS", "2MASS", "AllWISE"],
            {"-c": coord, "-c.rs": "60", "-sort": "_r"},
            f"g3_60_{epic}",
        )
        res["gaiadr3_bright_cone120"] = vizier_query(
            "I/355/gaiadr3",
            ["Source", "RA_ICRS", "DE_ICRS", "Plx", "pmRA", "pmDE", "RUWE", "Gmag", "BP-RP", "NSS"],
            {"-c": coord, "-c.rs": "120", "Gmag": "<16.5", "-sort": "_r"},
            f"g3_br120_{epic}",
        )
        res["twomass_cone60"] = vizier_query(
            "II/246/out",
            ["2MASS", "RAJ2000", "DEJ2000", "Jmag", "e_Jmag", "Hmag", "e_Hmag",
             "Kmag", "e_Kmag", "Qflg", "Bflg", "Cflg"],
            {"-c": coord, "-c.rs": "60", "-sort": "_r"},
            f"2m_60_{epic}",
        )
        res["wds_cone120"] = vizier_query(
            "B/wds/wds",
            ["WDS", "Disc", "Comp", "pa1", "pa2", "sep1", "sep2", "mag1", "mag2", "Notes", "RAJ2000", "DEJ2000"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"wds_120_{epic}",
        )

        # B. Static Gaia DR3 & Ground-based Non-TESS/Non-K2 Variable / EB / Rotation risk
        res["gaia3_vclassre_120"] = vizier_query(
            "I/358/vclassre",
            ["Source", "Classifier", "Class", "RA_ICRS", "DE_ICRS"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"g3_vcls_{epic}",
        )
        res["gaia3_veb_120"] = vizier_query(
            "I/358/veb",
            ["Source", "Rank", "Freq", "ModelType", "DurE1", "DepthE1", "DurE2", "DepthE2", "RA_ICRS", "DE_ICRS"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"g3_veb_{epic}",
        )
        res["gaia3_vrm_120"] = vizier_query(
            "I/358/vrm",
            ["Source", "NSeg", "Prot", "Gunsp", "AIGmax", "RA_ICRS", "DE_ICRS"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"g3_vrm_{epic}",
        )
        res["gcvs_300"] = vizier_query(
            "B/gcvs/gcvs_cat",
            ["GCVS", "RAJ2000", "DEJ2000", "VarType", "magMax", "Period", "SpType", "VarName"],
            {"-c": coord, "-c.rs": "300", "-sort": "_r"},
            f"gcvs_300_{epic}",
        )
        res["asas3_300"] = vizier_query(
            "II/264/asas3",
            ["ASAS", "Per", "Vmax", "Vamp", "Class", "GCVS", "_RA", "_DE"],
            {"-c": coord, "-c.rs": "300", "-sort": "_r"},
            f"asas3_300_{epic}",
        )
        res["crts_120"] = vizier_query(
            "J/ApJS/213/9/table3",
            ["CRTS", "RAJ2000", "DEJ2000", "<Vmag>", "Per", "Vamp", "Cl", "f_Cl"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"crts_120_{epic}",
        )
        res["atlas_120"] = vizier_query(
            "J/AJ/156/241/table4",
            ["ATOID", "RAJ2000", "DEJ2000", "fp-period", "fp-lngfitper", "ls-Pday", "ls-c-med", "ls-o-med", "Class"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"atlas_120_{epic}",
        )
        res["asassn_180"] = vizier_query(
            "II/366/catv2021",
            ["ASASSN-V", "RAJ2000", "DEJ2000", "Vmag", "Amp", "Per", "Type", "Prob", "GaiaDR3"],
            {"-c": coord, "-c.rs": "180", "-sort": "_r"},
            f"asassn_180_{epic}",
        )
        res["ztf_per_120"] = vizier_query(
            "J/ApJS/249/18/table2",
            ["ID", "RAJ2000", "DEJ2000", "Per", "gmag", "rmag", "gAmp", "rAmp", "Type"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"ztf_t2_120_{epic}",
        )
        res["ztf_sus_120"] = vizier_query(
            "J/ApJS/249/18/table3",
            ["ID", "RAJ2000", "DEJ2000", "gmag", "rmag", "Per-g", "Per-r", "gAmp", "rAmp"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"ztf_t3_120_{epic}",
        )
        res["kelt_var_120"] = vizier_query(
            "J/AJ/155/39/Variables",
            ["2MASS", "RAJ2000", "DEJ2000", "Jmag", "Hmag", "Per-LS"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"kelt_var_120_{epic}",
        )
        res["kelt_rot_120"] = vizier_query(
            "J/AJ/155/39/table6",
            ["2MASS", "Vmag", "Prot", "FAP", "Var", "_RA", "_DE"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"kelt_rot_120_{epic}",
        )

        # C. STRICTLY K2 Campaign 6 Only Prior Signals, EBs, Rotation, Flares (verified =6 syntax!)
        res["kruse19_cand_c6_120"] = vizier_query(
            "J/ApJS/244/11/table7",
            ["EPIC", "m_EPIC", "C", "Per", "Dur", "Depth", "Rp/R*", "Rp", "R*", "a/R*", "_RA", "_DE"],
            {"C": "=6", "-c": coord, "-c.rs": "120"},
            f"kruse19_t7_c6_{epic}",
        )
        res["kruse19_cand_c6_exact"] = vizier_query(
            "J/ApJS/244/11/table7",
            ["EPIC", "m_EPIC", "C", "Per", "Dur", "Depth", "Rp/R*", "Rp", "R*", "a/R*"],
            {"C": "=6", "EPIC": f"={epic}"},
            f"kruse19_t7_ex_{epic}",
        )
        res["kruse19_eb_c6_exact"] = vizier_query(
            "J/ApJS/244/11/table9",
            ["EPIC", "m_EPIC", "C", "Per", "Dur", "Depth"],
            {"C": "=6", "EPIC": f"={epic}"},
            f"kruse19_t9_ex_{epic}",
        )
        res["zink21_cand_c6_exact"] = vizier_query(
            "J/AJ/162/259/table1",
            ["EPIC", "CAMP", "CAND", "MUTI", "Score", "Per", "Ratio", "Rad", "b", "MajAxis", "tDur", "R*", "M*", "VFlag"],
            {"CAMP": "=6", "EPIC": f"={epic}"},
            f"zink21_c6_ex_{epic}",
        )
        res["petigura18_cand_c6_120"] = vizier_query(
            "J/AJ/155/21/table1",
            ["Camp", "K2OI", "Kpmag", "R*", "Per", "Rp/R*", "T14", "b", "Rp", "EB", "_RA", "_DE"],
            {"Camp": "=6", "-c": coord, "-c.rs": "120"},
            f"petigura18_c6_{epic}",
        )
        res["raetz20_mdwarf_c6_120"] = vizier_query(
            "J/A+A/637/A22/tableb",
            ["EPIC", "Campaign", "Kpmag", "Rs", "Ms", "Teff", "SpType", "Prot", "Rper", "Sph", "Nflares(LC)", "nu(LC)", "_RA", "_DE"],
            {"Campaign": "=6", "-c": coord, "-c.rs": "120"},
            f"raetz20_c6_{epic}",
        )
        res["barros16_t3_c6_120"] = vizier_query(
            "J/A+A/594/A100/table3",
            ["Epic", "mag", "RAJ2000", "DEJ2000", "Per", "Depth", "T1-4", "Sec", "Gra"],
            {"Epic": C6_EPIC_RANGE, "-c": coord, "-c.rs": "120"},
            f"barros16_t3_c6_{epic}",
        )
        res["barros16_t5_c6_120"] = vizier_query(
            "J/A+A/594/A100/table5",
            ["Epic", "mag", "RAJ2000", "DEJ2000", "Per", "Depth", "T1-4", "Sec", "Gra"],
            {"Epic": C6_EPIC_RANGE, "-c": coord, "-c.rs": "120"},
            f"barros16_t5_c6_{epic}",
        )
        res["mayo18_cand_c6_exact"] = vizier_query(
            "J/AJ/155/136/Planets",
            ["EPIC", "Per", "a/R*", "Inc", "Rp/R*", "Rp/Re", "Kpmag", "PEB", "AFPP"],
            {"EPIC": f"={epic}"},
            f"mayo18_c6_ex_{epic}",
        )
        res["dressing17_cand_c6_120"] = vizier_query(
            "J/AJ/154/207/table3",
            ["EPIC", "K2OI", "Old-disp", "New-disp", "FPP-low", "FPP-high", "Rp/R*-K2SFF", "Per-K2SFF", "_RA", "_DE"],
            {"EPIC": C6_EPIC_RANGE, "-c": coord, "-c.rs": "120"},
            f"dressing17_c6_{epic}",
        )
        res["paudel18_ucd_c6_120"] = vizier_query(
            "J/ApJ/858/55/targets",
            ["Name", "EPIC", "Kpmag", "Jmag", "Cam", "SpT", "Nfl", "_RA", "_DE"],
            {"Cam": "=6", "-c": coord, "-c.rs": "120"},
            f"paudel18_c6_{epic}",
        )
        res["armstrong17_c6_120"] = vizier_query(
            "J/MNRAS/465/2634/table3",
            ["K2", "theta1", "theta2", "_RA", "_DE"],
            {"K2": C6_EPIC_RANGE, "-c": coord, "-c.rs": "120"},
            f"armstrong17_c6_{epic}",
        )

        # Add angular separations for Gaia DR3 tables & any coordinate-bearing hits
        for qname in ("gaiadr3_cone60", "gaiadr3_bright_cone120", "gaia3_vclassre_120", "gaia3_veb_120", "gaia3_vrm_120"):
            for row in res[qname]["rows"]:
                try:
                    row["sep_arcsec"] = round(ang_sep_arcsec(ra, dec, float(row["RA_ICRS"]), float(row["DE_ICRS"])), 3)
                except Exception:
                    row["sep_arcsec"] = None
        for qname in ("twomass_cone60", "wds_cone120", "gcvs_300", "crts_120", "atlas_120", "asassn_180", "ztf_per_120", "ztf_sus_120", "kelt_var_120"):
            for row in res[qname]["rows"]:
                try:
                    row["sep_arcsec"] = round(ang_sep_arcsec(ra, dec, float(row["RAJ2000"]), float(row["DEJ2000"])), 3)
                except Exception:
                    row["sep_arcsec"] = None

        out["targets"][key] = res

    out["cumulative_network_bytes"] = http_client.cumulative_bytes()
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")

    for key, res in out["targets"].items():
        print(f"\n================ {key} ================")
        for qname, qres in res.items():
            ok = qres["ok"]
            cnt = qres["count"]
            if (not ok) or cnt > 0:
                print(f"  {qname:26s}: ok={ok} rows={cnt} err={qres.get('error')}")
                for r in qres["rows"][:8]:
                    print("    ", r)
            else:
                print(f"  {qname:26s}: ok=True rows=0")
    print("\ncumulative_bytes:", out["cumulative_network_bytes"])


if __name__ == "__main__":
    run()
