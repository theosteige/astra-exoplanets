#!/usr/bin/env python3
"""
Step 0:
1) Extract ONLY static identifier/coordinate/photometric fields for the 3 target rows
   from k2/design/unused19/sample.csv (strictly skipping coverage, sector, timing,
   transit depth/duration, imaging, and split/role columns).
2) Compute period alias/harmonic tables (P/k, kP; NO transit epochs/timestamps).
3) Run zero-row CfA VizieR schema inspection (-meta.all) for all candidate static,
   Gaia DR3, K2 survey, variable/EB/rotation, and TESS catalogs so every subsequent
   query uses an explicit non-epoch, non-RV, non-coverage -out allowlist and
   server-side campaign filter excluding later campaigns and the 19-day C19 interval.

Strict compliance:
- Single-threaded, no bytecode (PYTHONDONTWRITEBYTECODE=1 python3 -B)
- Writes strictly inside ./bibunused
- Zero ESA TAP, ExoFOP, MAST, arxiv.org, OpenAlex
- Zero data rows fetched from VizieR in this step (-meta.all)
- Strictly relative paths in all outputs
"""
import csv
import hashlib
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bibunused/data", exist_ok=True)
os.makedirs("bibunused/reports", exist_ok=True)
os.makedirs("bibunused/scripts", exist_ok=True)

BLOCKED_HOSTS = (
    "arxiv.org",
    "gea.esac.esa.int",
    "mast.stsci.edu",
    "exofop.ipac.caltech.edu",
    "openalex.org",
)

TARGET_SPECS = [
    {
        "key": "T1_213844354",
        "epic": "213844354",
        "tic": "169683404",
        "gaia": "6765045873182592256",
        "twomass": "2MASS J19334255-2806252",
        "period_d": 10.4435906874,
        "radius_re": 1.509,
        "epic_campaign": "7",
    },
    {
        "key": "T2_245940514",
        "epic": "245940514",
        "tic": "49710644",
        "gaia": "2436606380916952704",
        "twomass": "2MASS J23283383-1112007",
        "period_d": 15.721180021,
        "radius_re": 1.805,
        "epic_campaign": "12",
    },
    {
        "key": "T3_205961768",
        "epic": "205961768",
        "tic": "240625745",
        "gaia": "2596630265296144384",
        "twomass": "2MASS J22371271-1559139",
        "period_d": 8.292694225,
        "radius_re": 2.323,
        "epic_campaign": "3",
    },
]

# Allowed static identifier/astrometry/stellar columns ONLY from k2/design/unused19/sample.csv
ALLOWED_SAMPLE_COLS = (
    "epic", "tid", "Gaia", "tm_name", "ra", "dec", "pmra", "pmdec",
    "t", "r", "mass", "lum", "mag", "Tmag", "plx", "e_plx", "Kmag", "Jmag",
)

CATALOGS_TO_INSPECT = [
    # Static cross-ID & Gaia DR3 (CfA VizieR only; no ESA TAP)
    "IV/39/tic82",
    "J/ApJS/224/2/table5",   # Huber+2016 EPIC
    "II/328/allwise",
    "I/322A/out",            # UCAC4
    "I/355/gaiadr3",
    "I/357/tbooc",
    "I/357/tboeb",
    "I/357/acc",
    "I/357/vim",
    "I/358/vclassre",
    "I/358/veb",
    "I/358/vpltrans",
    "I/358/vrm",
    "I/358/vst",
    "I/358/varisum",
    # K2 planet & EB surveys covering C3, C7, C12
    "J/ApJS/222/14",         # Vanderburg+2016 C0-C3
    "J/ApJS/226/7",          # Crossfield+2016 C0-C4
    "J/A+A/594/A100",        # Barros+2016 C1-C6
    "J/AJ/152/47",           # Adams+2016 USP C0-C5
    "J/AJ/154/207",          # Dressing+2017 M-dwarf C0-C8
    "J/AJ/155/21",           # Petigura+2018 C0-C10
    "J/AJ/155/136",          # Mayo+2018 C0-C10
    "J/AJ/156/277",          # Livingston+2018 C0-C10
    "J/ApJS/244/11",         # Kruse+2019 C0-C8
    "J/AJ/157/169",          # Dattilo+2019 C12/multi
    "J/AJ/158/87",           # Dressing+2019 M-dwarf K2
    "J/A+A/625/A31",         # Heller+2019 TLS K2
    "J/ApJS/247/28",         # Hardegree-Ullman+2020 K2
    "J/A+A/642/A121",        # Castro-Gonzalez+2020 K2 C12-C17
    "J/AJ/162/259/table1",   # Zink+2021 Scaling K2 IV PCs (NEVER table2 coverage!)
    "J/AJ/163/244",          # Christiansen+2022 Scaling K2 V
    "J/PSJ/2/152",           # Adams+2021 USP K2
    "J/MNRAS/509/1075",      # Castro-Gonzalez+2022 K2-OjOS
    "J/AJ/170/183",          # Hardegree-Ullman+2025 Scaling K2 VIII
    # K2 rotation, flares, variability, EBs
    "J/A+A/635/A43/table2",  # Reinhold & Hekker 2020 K2 rotation
    "J/A+A/645/A42",         # Ilin+2021 K2 flares
    "J/MNRAS/456/2260",      # Armstrong+2016 K2 variability C0-C4
    "J/MNRAS/452/3561",      # LaCourse+2015 K2 EBs
    # General Variable / EB / Binary / Cluster / TESS static catalogs
    "B/vsx/vsx",
    "B/gcvs/gcvs_cat",
    "II/366/catv2021",       # ASAS-SN var
    "J/ApJS/249/18/table2",  # ZTF Chen+2020
    "J/A+A/705/A247",        # ZTF Arevalo+2026
    "J/AJ/156/241/table4",   # ATLAS Heinze+2018
    "J/ApJS/213/9/table3",   # CRTS Drake+2014
    "J/ApJS/258/16/tess-ebs",# Prsa+2022 TESS EBs (strictly no epoch/sector cols!)
    "J/ApJS/254/39",         # Guerrero+2021 TOI (strictly no epoch/sector cols!)
    "J/AJ/161/273",          # Olmschenk+2021 TESS
    "J/MNRAS/498/1726",      # Montalto+2020 TESS
    "J/MNRAS/529/1802",      # Doyle+2024 TESS M-dwarfs
    "J/AJ/170/287",          # ExoMiner++ (strictly no epoch/sector cols!)
    "J/MNRAS/506/2269",      # El-Badry+2021 wide binaries
    "J/A+A/657/A7/tablea3",  # Kervella+2022 CPM
    "J/AJ/165/267/table1",   # Hardegree-Ullman+2023
    "J/A+A/673/A114",        # Hunt & Reffert 2023 clusters
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_static_sample_rows():
    needed = {s["epic"] for s in TARGET_SPECS}
    rows = {}
    with open("k2/design/unused19/sample.csv", newline="") as f:
        reader = csv.DictReader(f)
        for r in reader:
            ep = str(r.get("epic", "")).strip()
            if ep in needed:
                rows[ep] = {c: r.get(c, "").strip() for c in ALLOWED_SAMPLE_COLS}
    return rows


def period_aliases(period_d):
    out = {}
    for k in (1, 2, 3, 4, 5, 6):
        out[f"P/{k}"] = round(period_d / k, 6)
    for k in (2, 3, 4):
        out[f"{k}P"] = round(period_d * k, 6)
    # 3/2 and 2/3 resonances/aliases
    out["2P/3"] = round(2.0 * period_d / 3.0, 6)
    out["3P/2"] = round(1.5 * period_d, 6)
    return out


def fetch_text(url, timeout=18):
    low = url.lower()
    if any(b in low for b in BLOCKED_HOSTS):
        return 0, f"BLOCKED: {url}"
    req = urllib.request.Request(url, headers={"User-Agent": "bibunused-audit/1.0 (metadata-only; zero-row-schema)"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(2_500_000).decode("utf-8", errors="replace")
    except Exception as e:
        return 0, str(e)


def inspect_catalog(cat):
    url = f"https://vizier.cfa.harvard.edu/viz-bin/votable?-source={urllib.parse.quote(cat)}&-meta.all"
    st, txt = fetch_text(url)
    tables = []
    if st == 200:
        for rm in re.finditer(r'<RESOURCE[^>]*name="([^"]+)"[^>]*>(.*?)</RESOURCE>', txt, re.S):
            rdesc_m = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', rm.group(2), re.S)
            rdesc = re.sub(r"\s+", " ", rdesc_m.group(1)).strip()[:180] if rdesc_m else ""
            for tm in re.finditer(r'<TABLE\s+name="([^"]+)"[^>]*>(.*?)</TABLE>', rm.group(2), re.S):
                tname = tm.group(1)
                tbody = tm.group(2)
                fields = []
                for fm in re.finditer(r'<FIELD\s+name="([^"]+)"([^>]*)>(.*?)</FIELD>', tbody, re.S):
                    fname = fm.group(1)
                    fbody = fm.group(3)
                    dm = re.search(r'<DESCRIPTION>(.*?)</DESCRIPTION>', fbody, re.S)
                    fdesc = re.sub(r"\s+", " ", dm.group(1)).strip()[:120] if dm else ""
                    fields.append({"name": fname, "desc": fdesc})
                tables.append({
                    "table": tname,
                    "resource_desc": rdesc,
                    "n_fields": len(fields),
                    "fields": fields,
                })
    return {"catalog": cat, "status": st, "tables": tables}


def main():
    sample_rows = load_static_sample_rows()
    targets_out = {}
    for spec in TARGET_SPECS:
        ep = spec["epic"]
        sr = sample_rows.get(ep)
        if not sr:
            raise RuntimeError(f"Missing EPIC {ep} in k2/design/unused19/sample.csv")
        # Verify cross-ID consistency with prompt
        assert sr["tid"] == spec["tic"], f"TIC mismatch for {ep}: {sr['tid']} vs {spec['tic']}"
        assert sr["Gaia"] == spec["gaia"], f"Gaia mismatch for {ep}: {sr['Gaia']} vs {spec['gaia']}"
        targets_out[spec["key"]] = {
            "spec": spec,
            "sample_static": sr,
            "period_aliases_d": period_aliases(spec["period_d"]),
        }
        print(
            f"[{spec['key']}] EPIC={ep} TIC={sr['tid']} Gaia={sr['Gaia']} 2MASS={sr['tm_name']} "
            f"RA={sr['ra']} Dec={sr['dec']} Teff={sr['t']} R*={sr['r']} Tmag={sr['Tmag']} "
            f"P={spec['period_d']} R_p={spec['radius_re']} C={spec['epic_campaign']}",
            flush=True,
        )

    schemas = {}
    for cat in CATALOGS_TO_INSPECT:
        info = inspect_catalog(cat)
        schemas[cat] = info
        print(f"SCHEMA {cat}: st={info['status']} n_tables={len(info['tables'])}", flush=True)
        for tb in info["tables"]:
            cols = [f["name"] for f in tb["fields"]]
            epoch_like = [
                f["name"] for f in tb["fields"]
                if re.search(r"(?:^t0$|^t_0$|^tc$|epoch|bjd|bkjd|hjd|mjd|btjd|time|sector|sec\b|rv\b|vrad|spec)", f["name"], re.I)
                or re.search(r"\b(?:epoch|bjd|bkjd|hjd|mjd|btjd|transit time|mid-transit|sector|radial velocity)\b", f["desc"], re.I)
            ]
            camp_like = [
                f["name"] for f in tb["fields"]
                if re.search(r"camp|^c$|k2c", f["name"], re.I) or re.search(r"campaign", f["desc"], re.I)
            ]
            print(f"  {tb['table']} ({tb['n_fields']} cols) camp={camp_like} epoch/sec/rv={epoch_like} | cols={cols[:16]}", flush=True)
        time.sleep(0.05)

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "Zero-row VizieR schema check (-meta.all); static sample IDs/coords only; no ESA TAP/ExoFOP/MAST/arxiv/OpenAlex; no epochs/coverage/later-campaign",
        "sample_csv_relpath": "k2/design/unused19/sample.csv",
        "sample_csv_sha256": sha256_file("k2/design/unused19/sample.csv"),
        "targets": targets_out,
        "vizier_schemas": schemas,
    }
    out_path = "bibunused/data/00_targets_and_schemas.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({os.path.getsize(out_path)} bytes)", flush=True)


if __name__ == "__main__":
    main()
