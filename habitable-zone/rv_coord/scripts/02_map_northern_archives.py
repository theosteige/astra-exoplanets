#!/usr/bin/env python3
"""Step 2: Strictly METADATA-ONLY mapping of independent northern precision RV archives:
1) DACE public HARPN (5,425 spectra across 43+ targets) cross-matched against Gaia nearby,
   CARMENES DR1, CLS, HARPS, ESPRESSO, NEA, and prior-557 exclusions.
2) Untested northern CARMENES DR1 candidate stars checked across:
   - DACE HARPN
   - VizieR CfA published RV catalogs (Butler+17 HIRES, Tal-Or+19 HIRES, Heidari+24 SOPHIE,
     Hobson+24 SOPHIE, Maldonado+20 HARPS-N, Pinamonti+22 HARPS-N, Diaz+16 SOPHIE, etc.)
   - CADC TAP (CFHT SPIRou & ESPaDOnS public observation counts)
   - KOA TAP (Keck HIRES public observation counts)
ZERO holdout RV values are retrieved or read here."""
import io
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
PRIOR = Path(__import__('os').environ['PREV'])
RV_NEON = Path(__file__).resolve().parent.parent.parent / "rv_neon"

VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
KOA_TAP = "https://koa.ipac.caltech.edu/TAP/sync"


def teff_from_bprp(bp_rp: np.ndarray) -> np.ndarray:
    c_tab = np.array([0.80, 1.00, 1.20, 1.50, 1.85, 2.00, 2.20, 2.45, 2.75, 3.10, 3.55, 4.10, 4.70])
    t_tab = np.array([5850, 5200, 4600, 4150, 3850, 3700, 3550, 3400, 3250, 3100, 2950, 2750, 2550])
    return np.interp(bp_rp, c_tab, t_tab)


def kopparapu_hz(mass, rad, teff):
    tc = np.clip(teff, 2600.0, 7200.0)
    ts = tc - 5780.0
    lum = (rad ** 2) * ((teff / 5778.0) ** 4)
    def seff(s0, a, b, c, d):
        return s0 + a * ts + b * ts**2 + c * ts**3 + d * ts**4
    s_rv = seff(1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15)
    s_em = seff(0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16)
    return 365.25636 * (np.sqrt(lum / s_rv) ** 1.5) / np.sqrt(mass), 365.25636 * (np.sqrt(lum / s_em) ** 1.5) / np.sqrt(mass)


def inventory_dace_harpn():
    print("=== 1. DACE PUBLIC HARPN INVENTORY (METADATA ONLY) ===", flush=True)
    hn = pd.read_parquet(DATA / "dace_harpn_meta.parquet")
    hn = hn[np.isfinite(hn["ra_deg"]) & np.isfinite(hn["dec_deg"]) & np.isfinite(hn["obs_start_mjd"])].copy()
    hn["night"] = np.floor(hn["obs_start_mjd"] + 0.5).astype(np.int64)
    hn["key"] = hn["target_name"].fillna("").str.strip()
    hn.loc[hn["key"] == "", "key"] = hn.loc[hn["key"] == "", "target_catname"].fillna("").str.strip()

    g = hn.groupby("key", as_index=False).agg(
        target_catname=("target_catname", lambda s: str(s.mode().iloc[0]) if len(s.mode()) else ""),
        n_harpn_spec=("obs_start_mjd", "size"),
        n_harpn_nights=("night", "nunique"),
        mjd_min=("obs_start_mjd", "min"),
        mjd_max=("obs_start_mjd", "max"),
        ra_deg=("ra_deg", "median"),
        dec_deg=("dec_deg", "median"),
        sp_type=("sp_type", "first"),
        mag_v=("mag_v", "median"),
    ).sort_values("n_harpn_nights", ascending=False).reset_index(drop=True)
    g["span_d"] = g["mjd_max"] - g["mjd_min"]

    sc_g = SkyCoord(g["ra_deg"].to_numpy() * u.deg, g["dec_deg"].to_numpy() * u.deg)

    # Cross-match Gaia nearby, CARMENES, CLS, HARPS, NEA, prior_557
    nb = pd.read_csv(PRIOR / "results/nearby.csv", usecols=["tic", "ra16", "dec16", "mass", "rad", "color", "parallax", "ruwe"]).dropna(subset=["ra16", "dec16"]).reset_index(drop=True)
    idx, sep, _ = sc_g.match_to_catalog_sky(SkyCoord(nb["ra16"].to_numpy() * u.deg, nb["dec16"].to_numpy() * u.deg))
    g["tic"] = [int(nb.iloc[j]["tic"]) if s < 60.0 else -1 for j, s in zip(idx, sep.arcsec)]
    for col in ["mass", "rad", "color", "parallax"]:
        g[col] = [float(nb.iloc[j][col]) if s < 60.0 else np.nan for j, s in zip(idx, sep.arcsec)]

    carm = pd.read_parquet(RV_NEON / "data/carmenes_catalog_hz.parquet")
    idx, sep, _ = sc_g.match_to_catalog_sky(SkyCoord(carm["ra"].to_numpy() * u.deg, carm["dec"].to_numpy() * u.deg))
    g["carmenes_id"] = [str(carm.iloc[j]["carmenes_id"]) if s < 60.0 else "" for j, s in zip(idx, sep.arcsec)]
    g["n_carm_rv"] = [int(carm.iloc[j]["n_rv"]) if (s < 60.0 and pd.notna(carm.iloc[j]["n_rv"])) else 0 for j, s in zip(idx, sep.arcsec)]

    cls2 = pd.read_parquet(PRIOR / "data/rv/cls2.parquet")
    cls6_n = pd.read_parquet(PRIOR / "data/rv/cls6.parquet", columns=["CPS", "BJD"])
    cls_counts = cls6_n.groupby("CPS")["BJD"].apply(lambda s: int(np.floor(s).nunique())).to_dict()
    idx, sep, _ = sc_g.match_to_catalog_sky(SkyCoord(cls2["_RA"].to_numpy() * u.deg, cls2["_DE"].to_numpy() * u.deg))
    g["cls_cps"] = [str(cls2.iloc[j]["CPS"]) if s < 60.0 else "" for j, s in zip(idx, sep.arcsec)]
    g["n_cls_nights"] = [int(cls_counts.get(str(cls2.iloc[j]["CPS"]), 0)) if s < 60.0 else 0 for j, s in zip(idx, sep.arcsec)]

    prt = pd.read_csv(PRIOR / "results/rv_targets.csv")
    _, sep_p, _ = sc_g.match_to_catalog_sky(SkyCoord(prt["ra16"].fillna(prt["ra"]).to_numpy() * u.deg, prt["dec16"].fillna(prt["dec"]).to_numpy() * u.deg))
    g["in_prior_557"] = sep_p.arcsec < 90.0

    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)
    g["n_nea"] = [int((sc_g[i].separation(sc_nea).arcsec < 60.0).sum()) for i in range(len(g))]

    g["teff"] = np.where(np.isfinite(g["color"]), teff_from_bprp(np.where(np.isfinite(g["color"]), g["color"], 1.5)), np.nan)
    pin, pout = kopparapu_hz(np.where(np.isfinite(g["mass"]), g["mass"], 1.0), np.where(np.isfinite(g["rad"]), g["rad"], 1.0), np.where(np.isfinite(g["teff"]), g["teff"], 5778.0))
    ok = np.isfinite(g["mass"]) & np.isfinite(g["rad"]) & np.isfinite(g["teff"])
    g["p_hz_in_opt"] = np.where(ok, pin, np.nan)
    g["p_hz_out_opt"] = np.where(ok, pout, np.nan)

    g.to_csv(REPORTS / "dace_harpn_inventory.csv", index=False)
    print(f"DACE HARPN targets: {len(g)} (with >=15 nights: {(g['n_harpn_nights']>=15).sum()})", flush=True)
    print(g[["key", "sp_type", "mass", "n_harpn_nights", "span_d", "n_carm_rv", "n_cls_nights", "n_nea", "in_prior_557"]].head(35).to_string(index=False), flush=True)
    return g


def check_untested_carmenes_northern():
    print("\n=== 2. NORTHERN ARCHIVE METADATA FOR UNTESTED CARMENES DR1 CANDIDATES ===", flush=True)
    dmc = pd.read_csv(RV_NEON / "reports/disjoint_metadata_coverage.csv")
    # Also include GJ 810 B and YZ Cet from vetted list if not in dmc, plus untested & underpowered ones
    cls_res = pd.read_csv(RV_NEON / "reports/blind_holdout_cls_results.csv")
    cls_tested = set(cls_res["carmenes_id"])
    dace_res = pd.read_csv(RV_NEON / "reports/blind_holdout_results.csv")
    dace_tested = set(dace_res[dace_res["status"] == "tested"]["carmenes_id"])

    # Pick stars NOT decisively tested in DACE or CLS (or northern ones with 0 DACE)
    untested = dmc[(~dmc["carmenes_id"].isin(dace_tested))].copy().reset_index(drop=True)
    print(f"Checking {len(untested)} CARMENES candidates lacking DACE optical holdouts...", flush=True)

    # Load VizieR star tables (METADATA ONLY - target lists, NO RV time series!)
    viz_catalogs = {
        "Butler17_HIRES": ("J/AJ/153/208/table1", "_RAJ2000", "_DEJ2000", "Nobs"),
        "Heidari24_SOPHIE": ("J/A+A/681/A55/tablea1", "_RAJ2000", "_DEJ2000", None),
        "Hobson24_SOPHIE": ("J/A+A/688/A216/stars", "_RAJ2000", "_DEJ2000", None),
        "Maldonado20_HARPSN": ("J/A+A/644/A68/tablea1", "_RAJ2000", "_DEJ2000", None),
        "Pinamonti22_HARPSN": ("J/A+A/664/A65/stars", "_RAJ2000", "_DEJ2000", None),
    }

    rows = []
    for s in untested.itertuples():
        rec = {
            "carmenes_id": s.carmenes_id, "star": s.star, "ra": s.ra, "dec": s.dec,
            "P_cand": s.P_cand, "msini_me": s.msini_me, "dlnl_jit": s.dlnl_jit,
            "in_cls_tested": s.carmenes_id in cls_tested,
            "cadc_spirou_n": 0, "cadc_espadons_n": 0, "koa_hires_n": 0,
            "vizier_rv_hits": "",
        }
        # 1. CADC TAP (CFHT SPIRou & ESPaDOnS observation counts, metadata only!)
        try:
            q = (
                "SELECT instrument_name, COUNT(*) AS n "
                "FROM caom2.Observation "
                f"WHERE INTERSECTS(CIRCLE('ICRS', {s.ra:.5f}, {s.dec:.5f}, 0.025), position_bounds) = 1 "
                "AND collection = 'CFHT' AND instrument_name IN ('SPIRou', 'ESPaDOnS') "
                "GROUP BY instrument_name"
            )
            r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=15)
            if r.status_code == 200 and len(r.text.splitlines()) > 1:
                cdf = pd.read_csv(io.BytesIO(r.content))
                for cr in cdf.itertuples():
                    if cr.instrument_name == "SPIRou":
                        rec["cadc_spirou_n"] = int(cr.n)
                    elif cr.instrument_name == "ESPaDOnS":
                        rec["cadc_espadons_n"] = int(cr.n)
        except Exception as e:
            rec["cadc_err"] = str(e)[:40]

        # 2. KOA TAP (Keck HIRES public raw/reduced counts, metadata only!)
        try:
            q = (
                "SELECT COUNT(*) AS n FROM koa_hires "
                f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {s.ra:.5f}, {s.dec:.5f}, 0.02)) = 1 "
                "AND imagetyp = 'object'"
            )
            r = requests.get(KOA_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=12)
            if r.status_code == 200 and len(r.text.splitlines()) > 1:
                kdf = pd.read_csv(io.BytesIO(r.content))
                rec["koa_hires_n"] = int(kdf.iloc[0, 0])
        except Exception:
            pass

        # 3. VizieR CfA targeted RV catalogs cone check (25" radius, metadata only: count rows in catalog!)
        vhits = []
        for vlabel, vcat in [
            ("Butler17_HIRES", "J/AJ/153/208/table1"),
            ("TalOr19_HIRES", "J/MNRAS/484/L8"),
            ("Heidari24_SOPHIE", "J/A+A/681/A55"),
            ("Hobson24_SOPHIE", "J/A+A/688/A216"),
            ("Maldonado20_HARPSN", "J/A+A/644/A68"),
            ("Pinamonti22_HARPSN", "J/A+A/664/A65"),
            ("Diaz16_SOPHIE", "J/A+A/585/A134"),
        ]:
            try:
                r = requests.get(
                    VIZIER_CFA,
                    params={
                        "-source": vcat,
                        "-c": f"{s.ra:.5f} {s.dec:+.5f}",
                        "-c.rs": "45",
                        "-out.max": "5",
                        "-out": "_r",
                    },
                    timeout=10,
                )
                dlines = [l for l in r.text.splitlines() if l and not l.startswith("#") and not l.startswith("-") and not l.startswith("_r")]
                # Skip unit/header line (usually 2 header lines after #)
                n_hit = max(0, len(dlines) - 1) if len(dlines) >= 2 else 0
                if n_hit > 0:
                    vhits.append(f"{vlabel}:{n_hit}")
            except Exception:
                pass
        rec["vizier_rv_hits"] = ",".join(vhits)
        rows.append(rec)
        print(f"  {s.carmenes_id:12s} {s.star:18s} P={s.P_cand:6.2f}d | SPIRou={rec['cadc_spirou_n']:4d} ESPaDOnS={rec['cadc_espadons_n']:3d} KOA_HIRES={rec['koa_hires_n']:3d} | VizieR=[{rec['vizier_rv_hits']}]", flush=True)
        time.sleep(0.15)

    out = pd.DataFrame(rows)
    out.to_csv(REPORTS / "northern_carmenes_archive_coverage.csv", index=False)
    print(f"\nSaved {REPORTS / 'northern_carmenes_archive_coverage.csv'}", flush=True)


if __name__ == "__main__":
    inventory_dace_harpn()
    check_untested_carmenes_northern()
