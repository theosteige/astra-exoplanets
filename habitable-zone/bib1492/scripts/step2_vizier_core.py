#!/usr/bin/env python3
"""Step 2: CfA VizieR ASU-TSV audit — Gaia DR3 (astrometry/neighbors/NSS/var),
KIC (target + 60" neighbors), 2MASS, AllWISE, and Host Stellar Parameters
(DR25 legacy giant 1.802 R_sun vs Gaia/Berger K dwarf 0.653 R_sun), plus
rotation/activity/flare catalogs.

Strictly static public catalog metadata from vizier.cfa.harvard.edu only.
Explicitly excludes RV/velocity, transit-time, TTV, light curve, image, and TESS data.
"""
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path("./bib1492/raw")
OUT_DIR.mkdir(parents=True, exist_ok=True)

ALLOWED_HOSTS = {"vizier.cfa.harvard.edu"}
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
USER_AGENT = "bib1492-static-audit/1.0 (paced single-worker)"

RA0 = 288.59712428133
DEC0 = 41.03644654033
COORD = f"{RA0:.8f}+{DEC0:.8f}"
KIC_ID = "5780930"
GAIA_DR3_ID = "2102111102390564864"

# Any column name matching these substrings (case-insensitive) is never requested/retained
FORBIDDEN_COL_SUBSTR = ("rv", "radvel", "vrad", "vbroad", "grvs", "rvs", "ttv", "tess", "tic")


def parse_asu_tsv(text: str) -> dict:
    """Parse VizieR ASU-TSV output into tables -> {table_id: {columns, units, rows}}."""
    tables = {}
    cur_table = None
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("#RESOURCE="):
            pass
        elif line.startswith("#TABLE="):
            cur_table = line.split("=", 1)[1].strip()
            tables.setdefault(cur_table, {"columns": [], "units": [], "rows": []})
        elif not line.startswith("#") and line.strip():
            # Header block: colnames, units, dashes, then data rows until blank line
            if cur_table is None:
                cur_table = "default"
                tables.setdefault(cur_table, {"columns": [], "units": [], "rows": []})
            cols = [c.strip() for c in line.split("\t")]
            units = []
            if i + 1 < len(lines) and not lines[i + 1].startswith("#"):
                units = [u.strip() for u in lines[i + 1].split("\t")]
            # Advance past dashes line
            j = i + 2
            if j < len(lines) and set(lines[j].replace("\t", "").strip()) <= {"-", " "}:
                j += 1
            rows = []
            while j < len(lines) and lines[j].strip() and not lines[j].startswith("#"):
                vals = [v.strip() for v in lines[j].split("\t")]
                if len(vals) < len(cols):
                    vals += [""] * (len(cols) - len(vals))
                row = {}
                for c, v in zip(cols, vals):
                    low = c.lower()
                    if any(b in low for b in ("rv", "radvel", "vrad", "vbroad", "grvs", "rvs")):
                        continue
                    row[c] = v
                rows.append(row)
                j += 1
            safe_cols = [c for c in cols if not any(b in c.lower() for b in ("rv", "radvel", "vrad", "vbroad", "grvs", "rvs"))]
            tables[cur_table] = {"columns": safe_cols, "units": units, "rows": rows}
            i = j
            continue
        i += 1
    return tables


def viz_query(params: dict, label: str, receipts: list) -> dict:
    parsed = urllib.parse.urlparse(VIZIER_ASU)
    assert parsed.hostname in ALLOWED_HOSTS, f"Disallowed host: {parsed.hostname}"
    qs = urllib.parse.urlencode(params, doseq=True)
    url = f"{VIZIER_ASU}?{qs}"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    t0 = time.time()
    ts = datetime.now(timezone.utc).isoformat()
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            status = resp.status
            raw = resp.read().decode("utf-8", errors="replace")
    except Exception as e:
        receipts.append({
            "label": label,
            "url": url,
            "timestamp_utc": ts,
            "error": str(e),
        })
        time.sleep(0.5)
        return {"error": str(e), "tables": {}}

    elapsed = round(time.time() - t0, 3)
    tables = parse_asu_tsv(raw)
    nrows = sum(len(t["rows"]) for t in tables.values())
    receipts.append({
        "label": label,
        "url": url,
        "timestamp_utc": ts,
        "http_status": status,
        "elapsed_s": elapsed,
        "ntables": len(tables),
        "nrows": nrows,
    })
    time.sleep(0.5)
    return {"tables": tables}


def main():
    receipts = []
    out = {}

    # 1. Gaia DR3 primary star (explicit non-RV columns!)
    gaia_out_cols = [
        "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "RPlx",
        "PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
        "RUWE", "epsi", "sepsi", "IPDfmp", "IPDfow", "Dup",
        "Gmag", "e_Gmag", "BPmag", "e_BPmag", "RPmag", "e_RPmag", "BP-RP",
        "Teff", "logg", "[Fe/H]", "Dist", "AG", "E(BP-RP)",
        "NSS", "VarFlag", "Gal", "QSO", "o_Gmag", "Nper", "Solved", "gofAL", "chi2AL",
    ]
    out["gaiadr3_primary"] = viz_query(
        {"-source": "I/355/gaiadr3", "Source": GAIA_DR3_ID, "-out": ",".join(gaia_out_cols), "-out.max": "10"},
        "viz_gaiadr3_primary",
        receipts,
    )

    # 2. Gaia DR3 60" cone (positional aliases, blends, aperture dilution)
    gaia_cone_cols = [
        "_r", "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "pmRA", "pmDE",
        "Gmag", "BP-RP", "RUWE", "IPDfmp", "NSS", "VarFlag", "Teff", "logg",
    ]
    out["gaiadr3_cone_60arcsec"] = viz_query(
        {"-source": "I/355/gaiadr3", "-c": COORD, "-c.rs": "60", "-out": ",".join(gaia_cone_cols), "-sort": "_r", "-out.max": "200"},
        "viz_gaiadr3_cone_60arcsec",
        receipts,
    )

    # 3. Gaia DR3 180" co-moving companion check (filter Plx around primary Plx)
    p_rows = next(iter(out["gaiadr3_primary"]["tables"].values()), {}).get("rows", [])
    if p_rows and p_rows[0].get("Plx"):
        plx0 = float(p_rows[0]["Plx"])
        out["gaiadr3_comoving_180arcsec"] = viz_query(
            {
                "-source": "I/355/gaiadr3",
                "-c": COORD,
                "-c.rs": "180",
                "Plx": f"{plx0 - 2.0:.3f}..{plx0 + 2.0:.3f}",
                "-out": ",".join(gaia_cone_cols),
                "-sort": "_r",
                "-out.max": "100",
            },
            "viz_gaiadr3_comoving_180arcsec",
            receipts,
        )

    # 4. Gaia DR3 paramp (GSP-Phot / FLAME radius, mass, Teff, logg, evol)
    paramp_cols = [
        "Source", "Teff", "b_Teff", "B_Teff", "logg", "b_logg", "B_logg",
        "[M/H]", "Dist", "AG", "E(BP-RP)", "Rad", "Rad-Flame", "b_Rad-Flame", "B_Rad-Flame",
        "Lum-Flame", "Mass-Flame", "Age-Flame", "Evol", "SpType-ELS", "Flag-Flame",
    ]
    out["gaiadr3_paramp"] = viz_query(
        {"-source": "I/355/paramp", "Source": GAIA_DR3_ID, "-out": ",".join(paramp_cols), "-out.max": "10"},
        "viz_gaiadr3_paramp",
        receipts,
    )

    # 5. Gaia DR3 NSS (I/357) and Variability (I/358)
    out["gaiadr3_nss"] = viz_query(
        {"-source": "I/357", "Source": GAIA_DR3_ID, "-out": "Source", "-out.max": "20"},
        "viz_gaiadr3_nss",
        receipts,
    )
    out["gaiadr3_var"] = viz_query(
        {"-source": "I/358", "Source": GAIA_DR3_ID, "-out.max": "20"},
        "viz_gaiadr3_var",
        receipts,
    )

    # 6. KIC (V/133/kic) 60" cone + 2MASS + AllWISE
    out["kic_cone_60arcsec"] = viz_query(
        {"-source": "V/133/kic", "-c": COORD, "-c.rs": "60", "-out": "_r,KIC,RAJ2000,DEJ2000,kepmag,gmag,rmag,imag,zmag,Jmag,Hmag,Kmag,Teff,logg,[Fe/H],Rad,E(B-V),Cont,g-r", "-sort": "_r", "-out.max": "100"},
        "viz_kic_cone_60arcsec",
        receipts,
    )
    out["twomass_15arcsec"] = viz_query(
        {"-source": "II/246/out", "-c": COORD, "-c.rs": "15", "-out": "_r,2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,Rflg,Bflg,Cflg,Xflg,Aflg", "-sort": "_r", "-out.max": "20"},
        "viz_twomass_15arcsec",
        receipts,
    )
    out["allwise_15arcsec"] = viz_query(
        {"-source": "II/328/allwise", "-c": COORD, "-c.rs": "15", "-out": "_r,AllWISE,RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,W4mag,ccf,ex,var,qph", "-sort": "_r", "-out.max": "20"},
        "viz_allwise_15arcsec",
        receipts,
    )

    # 7. Host Stellar Parameter & Activity/Rotation/Flare Catalogs (by KIC or 5" cone)
    # Note: for spectroscopic surveys (CKS, LAMOST, SWEET-Cat), explicitly avoid RV columns
    stellar_catalogs = [
        ("huber2014_q1q16", {"-source": "J/ApJS/211/2", "KIC": KIC_ID, "-out.max": "10"}),
        ("huber2016_kisp", {"-source": "J/ApJS/224/2", "KIC": KIC_ID, "-out.max": "10"}),
        ("mathur2017_dr25_stellar", {"-source": "J/ApJS/229/30", "KIC": KIC_ID, "-out.max": "10"}),
        ("berger2018_dr2_radii", {"-source": "J/ApJ/866/99", "KIC": KIC_ID, "-out.max": "10"}),
        ("berger2020_gkspc_star", {"-source": "J/AJ/159/280", "KIC": KIC_ID, "-out.max": "10"}),
        ("berger2020_gkspc_planet", {"-source": "J/AJ/160/108", "KIC": KIC_ID, "-out.max": "10"}),
        ("petigura2017_cks1", {"-source": "J/AJ/154/107", "-c": COORD, "-c.rs": "5", "-out": "_r,KOI,Teff,logg,[Fe/H],vsini,Vmag,Kpmag", "-out.max": "10"}),
        ("johnson2017_cks2", {"-source": "J/AJ/154/108", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("fulton2018_cks7", {"-source": "J/AJ/156/264", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("petigura2022_cks10", {"-source": "J/AJ/163/179", "KOI": "*3412*", "-out.max": "10"}),
        ("lamost_decat2015", {"-source": "J/ApJS/220/19", "-c": COORD, "-c.rs": "5", "-out": "_r,KIC,SpT,Teff,logg,[Fe/H]", "-out.max": "10"}),
        ("lamost_zong2018", {"-source": "J/ApJS/237/38", "-c": COORD, "-c.rs": "5", "-out": "_r,KIC,SpT,Teff,logg,[Fe/H]", "-out.max": "10"}),
        ("lamost_fu2020", {"-source": "J/ApJS/247/28", "-c": COORD, "-c.rs": "5", "-out": "_r,KIC,SpT,Teff,logg,[Fe/H]", "-out.max": "10"}),
        ("lamost_zong2020", {"-source": "J/ApJS/251/15", "-c": COORD, "-c.rs": "5", "-out": "_r,KIC,SpT,Teff,logg,[Fe/H]", "-out.max": "10"}),
        ("sweetcat_2024", {"-source": "J/A+A/691/A53", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("lu2025_uv_hz", {"-source": "J/ApJS/276/29", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("j2025_sed_valley", {"-source": "J/AJ/169/234", "-c": COORD, "-c.rs": "5", "-out.max": "10"}),
        ("mcquillan2014_rot", {"-source": "J/ApJS/211/24", "KIC": KIC_ID, "-out.max": "10"}),
        ("reinhold2013_rot", {"-source": "J/A+A/560/A4", "KIC": KIC_ID, "-out.max": "10"}),
        ("mazeh2015_koi_rot", {"-source": "J/ApJ/801/3", "KIC": KIC_ID, "-out.max": "10"}),
        ("santos2019_rot_mk", {"-source": "J/ApJS/244/21", "KIC": KIC_ID, "-out.max": "10"}),
        ("santos2021_rot_gf", {"-source": "J/ApJS/255/17", "KIC": KIC_ID, "-out.max": "10"}),
        ("mathur2023_sph", {"-source": "J/ApJ/952/131", "KIC": KIC_ID, "-out.max": "10"}),
        ("garcia2023_single", {"-source": "J/A+A/679/L12", "KIC": KIC_ID, "-out.max": "10"}),
        ("davenport2016_flares", {"-source": "J/ApJS/232/26", "KIC": KIC_ID, "-out.max": "10"}),
        ("yang2019_flares", {"-source": "J/ApJS/241/29", "KIC": KIC_ID, "-out.max": "10"}),
    ]
    out["stellar_and_rot"] = {}
    for key, qparams in stellar_catalogs:
        res = viz_query(qparams, f"viz_{key}", receipts)
        out["stellar_and_rot"][key] = res
        nrows = sum(len(t["rows"]) for t in res.get("tables", {}).values())
        print(f"  {key:26s}: {nrows} row(s)")

    payload = {"receipts": receipts, "data": out}
    out_path = OUT_DIR / "step2_vizier_core.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
