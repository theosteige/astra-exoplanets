#!/usr/bin/env python3
"""Third-pass targeted verification: KOA clean query, CADC strict point-in-polygon
query (CFHT/Subaru/HST/JWST/Gemini), full Gaia DR4 target metadata, MAST PS1 DR2
catalog, and cutout availability checks (Legacy Survey DR10, PS1, SDSS, 2MASS, DSS1/DSS2).
"""
import json
import math
from pathlib import Path
import requests

RA_2017 = 130.14671082072243
DEC_2017 = 18.796492301973693
dt = -17.5
RA_J2000 = RA_2017 + (48.27844 / 1000.0 / 3600.0) * dt / math.cos(math.radians(DEC_2017))
DEC_J2000 = DEC_2017 + (-92.23222 / 1000.0 / 3600.0) * dt

S = requests.Session()
S.headers.update({"User-Agent": "Mozilla/5.0 (compatible; archival-imaging-research/1.0)"})

out = {}

# 1. KOA clean check using SELECT TOP 10 *
koa_res = {}
koa_url = "https://koa.ipac.caltech.edu/TAP/sync"
for tbl in ["koa_nirc2", "koa_nirc", "koa_osiris", "koa_lris", "koa_mosfire", "koa_deimos", "koa_hires", "koa_kcwi", "koa_guider", "koa_reduced_data"]:
    q = f"SELECT TOP 10 * FROM {tbl} WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_J2000:.6f}, {DEC_J2000:.6f}, 0.03)) = 1"
    try:
        r = S.post(koa_url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
        if r.status_code == 200:
            lines = [l for l in r.text.strip().splitlines() if l.strip()]
            koa_res[tbl] = {"status": 200, "rows": max(0, len(lines) - 1), "sample": lines[:3]}
        else:
            koa_res[tbl] = {"status": r.status_code, "msg": r.text[:250]}
    except Exception as e:
        koa_res[tbl] = {"error": str(e)}
out["KOA_verified"] = koa_res
print("KOA:", {k: v.get("rows", v.get("status")) for k, v in koa_res.items()})

# 2. CADC strict CONTAINS(POINT, position_bounds)
cadc_url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
adql = f"""
SELECT TOP 200
    o.collection, o.instrument_name, o.observationID, o.target_name,
    p.productID, p.energy_bandpassName, p.time_bounds_lower, p.time_exposure,
    p.calibrationLevel, p.dataProductType, p.position_sampleSize
FROM caom2.Observation AS o
JOIN caom2.Plane AS p ON o.obsID = p.obsID
WHERE CONTAINS(POINT('ICRS', {RA_J2000:.6f}, {DEC_J2000:.6f}), p.position_bounds) = 1
  AND p.dataProductType = 'image'
  AND o.collection NOT IN ('K2', 'KEPLER', 'TESS')
"""
r = S.post(cadc_url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout=45)
if r.status_code == 200:
    lines = [l for l in r.text.strip().splitlines() if l.strip()]
    hdr = lines[0].split(",")
    rows = [dict(zip(hdr, l.split(","))) for l in lines[1:]]
    summary = {}
    for x in rows:
        k = f"{x['collection']}/{x['instrument_name']}/{x['energy_bandpassName']}/cal{x['calibrationLevel']}"
        summary[k] = summary.get(k, 0) + 1
    out["CADC_strict_contains"] = {"total": len(rows), "summary": summary, "rows": rows}
    print("CADC strict:", len(rows), summary)
else:
    out["CADC_strict_contains"] = {"status": r.status_code, "msg": r.text[:300]}
    print("CADC strict err:", r.status_code)

# 3. Gaia DR4 full catalog metadata for target + DR3 pm errors
gaia_url = "https://gea.esac.esa.int/tap-server/tap/sync"
for label, q in [
    ("dr4_full", "SELECT * FROM gaiadr4.gaia_source WHERE source_id = 660995883467817472"),
    ("dr3_full", "SELECT * FROM gaiadr3.gaia_source WHERE source_id = 660995883467817472"),
    ("dr2_full", "SELECT source_id, ref_epoch, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, astrometric_excess_noise, astrometric_excess_noise_sig, astrometric_gof_al, astrometric_chi2_al, astrometric_n_good_obs_al, duplicated_source, phot_g_mean_mag, phot_bp_rp_excess_factor FROM gaiadr2.gaia_source WHERE source_id = 660995883467817472"),
]:
    r = S.post(gaia_url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
    if r.status_code == 200:
        lines = [l for l in r.text.strip().splitlines() if l.strip()]
        if len(lines) >= 2:
            out[label] = dict(zip(lines[0].split(","), lines[1].split(",")))
            print(f"Gaia {label}: {len(out[label])} cols")
    else:
        out[label] = {"status": r.status_code, "msg": r.text[:250]}
        print(f"Gaia {label} err:", r.status_code)

# 4. MAST PS1 DR2 catalog cone search (15 arcsec)
ps1_cat_url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
r = S.get(ps1_cat_url, params={
    "ra": RA_J2000, "dec": DEC_J2000, "radius": 30.0 / 3600.0,
    "columns": "[objID,raMean,decMean,epochMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag,gMeanKronMag,rMeanKronMag,iMeanKronMag,zMeanKronMag,yMeanKronMag,qualityFlag,objInfoFlag]"
}, timeout=30)
if r.status_code == 200:
    lines = [l for l in r.text.strip().splitlines() if l.strip()]
    out["PS1_DR2_catalog"] = {"rows": max(0, len(lines) - 1), "lines": lines[:25]}
    print("PS1 DR2 catalog rows:", max(0, len(lines) - 1))
else:
    out["PS1_DR2_catalog"] = {"status": r.status_code, "msg": r.text[:250]}
    print("PS1 DR2 cat err:", r.status_code)

# 5. Check Legacy Survey viewer cutout + brick metadata
ls_test = {}
for layer in ["ls-dr10", "ls-dr9", "sdss", "decals-dr7"]:
    u = f"https://www.legacysurvey.org/viewer/cutout.fits?ra={RA_J2000:.6f}&dec={DEC_J2000:.6f}&size=64&layer={layer}&pixscale=0.262"
    try:
        r = S.head(u, timeout=20)
        ls_test[layer] = {"status": r.status_code, "content_type": r.headers.get("Content-Type"), "content_length": r.headers.get("Content-Length")}
    except Exception as e:
        ls_test[layer] = {"error": str(e)}
out["Legacy_cutout_check"] = ls_test
print("Legacy cutouts:", ls_test)

# 6. Check DSS1 (POSS-I) & DSS2 (POSS-II) via STScI DSS server
dss_test = {}
for surv in ["poss1_red", "poss1_blue", "poss2ukstu_red", "poss2ukstu_blue", "poss2ukstu_ir"]:
    u = f"https://archive.stsci.edu/cgi-bin/dss_search?v={surv}&r={RA_J2000:.6f}&d={DEC_J2000:.6f}&e=J2000&h=2.0&w=2.0&f=fits&c=none"
    try:
        r = S.head(u, timeout=20)
        dss_test[surv] = {"status": r.status_code, "content_type": r.headers.get("Content-Type")}
    except Exception as e:
        dss_test[surv] = {"error": str(e)}
out["DSS_check"] = dss_test
print("DSS check:", dss_test)

# 7. Check SkyView / IRSA 2MASS cutout availability
irsa_url = f"https://irsa.ipac.caltech.edu/SIA?COLLECTION=twomass_allsky&POS=circle+{RA_J2000:.6f}+{DEC_J2000:.6f}+0.01"
try:
    r = S.get(irsa_url, timeout=30)
    out["IRSA_2MASS_SIA"] = {"status": r.status_code, "len": len(r.text), "has_fits": ".fits" in r.text}
    print("IRSA 2MASS SIA:", r.status_code, len(r.text))
except Exception as e:
    out["IRSA_2MASS_SIA"] = {"error": str(e)}

Path("outputs/archive_search_part3.json").write_text(json.dumps(out, indent=2) + "\n")
print("Saved outputs/archive_search_part3.json")
