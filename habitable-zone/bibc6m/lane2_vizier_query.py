"""Lane 2c: Strictly allowlisted static + C6-only CfA VizieR queries.

Enforces:
- CfA VizieR only (vizier.cfa.harvard.edu)
- Explicit static column allowlist on EVERY query (no T0/epoch/BJD/HJD/MJD/JD/timing,
  no RV/spectra, no light curves/pixels/FFI/images/schedules)
- Server-side Campaign=6 filter (exact verified campaign column or C6 EPIC block
  212235321..212885935 for pre-C17 C1-C10 catalogs without a Campaign column)
- <= 1 req/s per host via http_client
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import http_client
from targets import TARGETS, is_forbidden_column

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
OUT_PATH = Path("bibc6m/lane2_vizier_results.json")
C6_EPIC_RANGE = "212235321..212885935"


def _assert_allowlist_safe(cols: list[str]) -> None:
    for c in cols:
        if is_forbidden_column(c):
            raise ValueError(f"Refusing forbidden column in allowlist: {c}")


def parse_tsv(text: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    header: list[str] | None = None
    skip_units_and_dashes = 0
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split("\t")]
        if header is None:
            header = parts
            skip_units_and_dashes = 2  # VizieR emits units line and dashes line
            continue
        if skip_units_and_dashes > 0:
            # Check if this is dashes or units line
            if all(set(p) <= {"-", " "} for p in parts if p):
                skip_units_and_dashes = 0
                continue
            skip_units_and_dashes -= 1
            if skip_units_and_dashes == 1:
                # units line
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
) -> dict[str, Any]:
    _assert_allowlist_safe(cols)
    params: dict[str, str] = {
        "-source": source,
        "-out": ",".join(cols),
        "-out.max": str(max_rows),
    }
    params.update(extra_params)
    r = http_client.get(VIZIER_ASU, params=params, note=note)
    if r.status_code != 200:
        return {
            "source": source,
            "status": r.status_code,
            "params": extra_params,
            "rows": [],
            "error": r.text[:200],
        }
    rows = parse_tsv(r.text)
    return {
        "source": source,
        "status": r.status_code,
        "cols": cols,
        "filter_params": extra_params,
        "count": len(rows),
        "rows": rows,
    }


def ang_sep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    d2r = math.pi / 180.0
    dra = (ra2 - ra1) * math.cos(0.5 * (dec1 + dec2) * d2r)
    ddec = dec2 - dec1
    return math.hypot(dra, ddec) * 3600.0


def run() -> None:
    out: dict[str, Any] = {"endpoint": VIZIER_ASU, "targets": {}}

    for key, t in TARGETS.items():
        ra = t["ra_deg"]
        dec = t["dec_deg"]
        epic = t["epic"]
        coord = f"{ra:.7f} {dec:+.7f}"
        res: dict[str, Any] = {}

        # --- PART A: Static Stellar / Astrometric / Photometric / Multiplicity ---
        res["epic_exact"] = vizier_query(
            "IV/34/epic",
            ["ID", "RAJ2000", "DEJ2000", "UCAC4", "2MASS", "SDSS", "OType", "Kpflag",
             "pmRA", "pmDEC", "Jmag", "Hmag", "Ksmag", "Kpmag", "Prox"],
            {"ID": epic},
            f"epic_exact_{epic}",
        )
        res["epic_cone120"] = vizier_query(
            "IV/34/epic",
            ["ID", "RAJ2000", "DEJ2000", "2MASS", "OType", "Kpmag", "Jmag", "Ksmag"],
            {"ID": C6_EPIC_RANGE, "-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"epic_cone120_c6_{epic}",
        )
        res["gaiadr3_cone60"] = vizier_query(
            "I/355/gaiadr3",
            ["Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "pmRA", "pmDE",
             "RUWE", "Gmag", "BPmag", "RPmag", "BP-RP", "NSS", "2MASS", "AllWISE"],
            {"-c": coord, "-c.rs": "60", "-sort": "_r"},
            f"gaia3_cone60_{epic}",
        )
        res["twomass_cone60"] = vizier_query(
            "II/246/out",
            ["2MASS", "RAJ2000", "DEJ2000", "Jmag", "e_Jmag", "Hmag", "e_Hmag",
             "Kmag", "e_Kmag", "Qflg", "Bflg", "Cflg"],
            {"-c": coord, "-c.rs": "60", "-sort": "_r"},
            f"2mass_cone60_{epic}",
        )
        res["wds_cone120"] = vizier_query(
            "B/wds/wds",
            ["WDS", "Disc", "Comp", "pa1", "pa2", "sep1", "sep2", "mag1", "mag2",
             "Notes", "RAJ2000", "DEJ2000"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"wds_cone120_{epic}",
        )

        # --- PART B: Static Gaia DR3 + Ground-based Non-TESS/Non-K2 Variable & EB Risk ---
        res["gaia3_vclassre_120"] = vizier_query(
            "I/358/vclassre",
            ["Source", "Classifier", "Class", "RA_ICRS", "DE_ICRS"],
            {"-c": coord, "-c.rs": "120", "-sort": "_r"},
            f"g3_vclass_{epic}",
        )
        res["gaia3_veb_120"] = vizier_query(
            "I/358/veb",
            ["Source", "Rank", "Freq", "ModelType", "DurE1", "DepthE1",
             "DurE2", "DepthE2", "RA_ICRS", "DE_ICRS"],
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
            ["ATOID", "RAJ2000", "DEJ2000", "fp-period", "fp-lngfitper",
             "ls-Pday", "ls-c-med", "ls-o-med", "Class"],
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

        # --- PART C: STRICTLY K2 Campaign 6 Only Prior Signals, EBs, Rotation, Flares ---
        # 1. Kruse+ 2019 (J/ApJS/244/11) — server-side C=6
        res["kruse19_cand_c6_120"] = vizier_query(
            "J/ApJS/244/11/table7",
            ["EPIC", "m_EPIC", "C", "Per", "Dur", "Depth", "Rp/R*", "Rp", "R*", "a/R*", "_RA", "_DE"],
            {"C": "6", "-c": coord, "-c.rs": "120"},
            f"kruse19_cand_c6_{epic}",
        )
        # Kruse+ 2019 table9 (EBs) has no RA/Dec columns, so check target + all 120" EPIC neighbors with C=6!
        neighbor_epics = sorted({epic} | {r.get("ID", "") for r in res["epic_cone120"]["rows"] if r.get("ID")})
        res["kruse19_eb_c6_neighbors"] = vizier_query(
            "J/ApJS/244/11/table9",
            ["EPIC", "m_EPIC", "C", "Per", "Dur", "Depth"],
            {"C": "6", "EPIC": ",".join(neighbor_epics)},
            f"kruse19_eb_c6_{epic}",
        )

        # 2. Zink+ 2021 (J/AJ/162/259/table1) — server-side CAMP=6 (CRITICAL: excludes C17!)
        res["zink21_cand_c6_neighbors"] = vizier_query(
            "J/AJ/162/259/table1",
            ["EPIC", "CAMP", "CAND", "MUTI", "Score", "Per", "Ratio", "Rad",
             "b", "MajAxis", "tDur", "R*", "M*", "VFlag"],
            {"CAMP": "6", "EPIC": ",".join(neighbor_epics)},
            f"zink21_c6_{epic}",
        )

        # 3. Petigura+ 2018 (J/AJ/155/21/table1) — server-side Camp=6
        res["petigura18_cand_c6_120"] = vizier_query(
            "J/AJ/155/21/table1",
            ["Camp", "K2OI", "Kpmag", "R*", "Per", "Rp/R*", "T14", "b", "Rp", "EB", "_RA", "_DE"],
            {"Camp": "6", "-c": coord, "-c.rs": "120"},
            f"petigura18_c6_{epic}",
        )

        # 4. Raetz+ 2020 (J/A+A/637/A22/tableb) — server-side Campaign=6 (M-dwarf rotation & flares)
        res["raetz20_mdwarf_c6_120"] = vizier_query(
            "J/A+A/637/A22/tableb",
            ["EPIC", "Campaign", "Kpmag", "Rs", "Ms", "Teff", "SpType", "Prot",
             "Rper", "Sph", "Nflares(LC)", "nu(LC)", "_RA", "_DE"],
            {"Campaign": "6", "-c": coord, "-c.rs": "120"},
            f"raetz20_c6_{epic}",
        )

        # 5. Barros+ 2016 (J/A+A/594/A100 table3 & table5, C1-C6 pre-C17) — server-side C6 EPIC range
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

        # 6. Mayo+ 2018 (J/AJ/155/136/Planets, C0-C10 pre-C17) — server-side C6 EPIC range
        res["mayo18_cand_c6_neighbors"] = vizier_query(
            "J/AJ/155/136/Planets",
            ["EPIC", "Per", "a/R*", "Inc", "Rp/R*", "Rp/Re", "Kpmag", "PEB", "AFPP"],
            {"EPIC": ",".join(neighbor_epics)},
            f"mayo18_c6_{epic}",
        )

        # 7. Dressing+ 2017 (J/AJ/154/207/table3, C1-C7 pre-C17) — server-side C6 EPIC range
        res["dressing17_cand_c6_120"] = vizier_query(
            "J/AJ/154/207/table3",
            ["EPIC", "K2OI", "Old-disp", "New-disp", "FPP-low", "FPP-high",
             "Rp/R*-K2SFF", "Per-K2SFF", "_RA", "_DE"],
            {"EPIC": C6_EPIC_RANGE, "-c": coord, "-c.rs": "120"},
            f"dressing17_c6_{epic}",
        )

        # 8. Paudel+ 2018 (J/ApJ/858/55/targets, K2 ultracool flares) — server-side Cam=6
        res["paudel18_ucd_c6_120"] = vizier_query(
            "J/ApJ/858/55/targets",
            ["Name", "EPIC", "Kpmag", "Jmag", "Cam", "SpT", "Nfl", "_RA", "_DE"],
            {"Cam": "6", "-c": coord, "-c.rs": "120"},
            f"paudel18_c6_{epic}",
        )

        # 9. Armstrong+ 2017 (J/MNRAS/465/2634/table3, pre-C17) — server-side C6 EPIC range
        res["armstrong17_c6_120"] = vizier_query(
            "J/MNRAS/465/2634/table3",
            ["K2", "theta1", "theta2", "_RA", "_DE"],
            {"K2": C6_EPIC_RANGE, "-c": coord, "-c.rs": "120"},
            f"armstrong17_c6_{epic}",
        )

        # Compute angular separations for Gaia DR3 60" cone for easy interpretation
        for row in res["gaiadr3_cone60"]["rows"]:
            try:
                row["sep_arcsec"] = round(
                    ang_sep_arcsec(ra, dec, float(row["RA_ICRS"]), float(row["DE_ICRS"])), 3
                )
            except Exception:
                row["sep_arcsec"] = None

        out["targets"][key] = res

    out["cumulative_network_bytes"] = http_client.cumulative_bytes()
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")

    # Concise stdout summary
    for key, res in out["targets"].items():
        print(f"\n================ {key} ================")
        for qname, qres in res.items():
            cnt = qres.get("count", 0)
            st = qres.get("status")
            if cnt > 0 or st != 200:
                print(f"  {qname:28s}: HTTP {st}, rows={cnt}")
                for r in qres["rows"][:5]:
                    print("    ", r)
            else:
                print(f"  {qname:28s}: HTTP {st}, rows=0")
    print("\ncumulative_bytes:", out["cumulative_network_bytes"])


if __name__ == "__main__":
    run()
