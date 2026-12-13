#!/usr/bin/env python3
"""Prong D: HADES HARPS-N Northern M-Dwarf Survey (Pinamonti+2022, J/A+A/664/A65/hades)
Strictly Blind Temporal-Epoch (Epoch 1 -> unretrieved Epoch 2) + Untouched Cross-Instrument (Tal-Or19/CLS) Discovery.

Strict blindness design:
1. Query VizieR CfA for Target + BJD ONLY (-out=Target,BJD, ZERO RV values!) to compute exact metadata midpoint split_bjd.
2. Enrich all 56 northern M dwarfs with Mass, Radius, Teff via CARMENES, NEA, and VizieR Gaia DR3 (Mann+2019 M_K/Bp-Rp fallback).
3. Lock pool & split_bjd into rv_coord/locks/prongD_hades_lock.json.
4. Retrieve ONLY Epoch 1 (BJD < split_bjd) server-side via VizieR CfA filter `BJD=<split_bjd`, asserting max(BJD) < split_bjd.
   Epoch 2 RVs (BJD >= split_bjd) and independent Tal-Or+2019 HIRES / untouched CLS RVs remain STRICTLY UNRETRIEVED until SHA-256 seal.
5. Run white-noise + celerite2 RotationTerm GP HZ search with known-planet subtraction and simultaneous CaII/Halpha/NaI/HeI vetting.
"""
import io
import json
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy import stats

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve
import importlib.util

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
LOCKS = ROOT / "locks"
EP1_DIR = DATA / "prongD_hades_ep1_only"
EP1_DIR.mkdir(parents=True, exist_ok=True)
RV_NEON = ROOT.parent / "rv_neon"

VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    lines = [ln for ln in text.splitlines() if not ln.startswith("#") and ln.strip() != ""]
    if len(lines) < 3:
        return pd.DataFrame()
    header = [c.strip() for c in lines[0].split("\t")]
    # Skip units row (line 1) and dashes row (line 2)
    data_lines = []
    for ln in lines[3:]:
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) == len(header):
            data_lines.append(parts)
    if not data_lines:
        return pd.DataFrame()
    return pd.DataFrame(data_lines, columns=header)


def fetch_hades_bjd_meta_only() -> pd.DataFrame:
    """Fetch ONLY Target and BJD (NO RV values!) to compute exact metadata split_bjd."""
    cpath = DATA / "hades_bjd_meta_only.parquet"
    if cpath.exists():
        return pd.read_parquet(cpath)
    r = requests.get(
        VIZIER_URL,
        params={"-source": "J/A+A/664/A65/hades", "-out": "Target,BJD", "-out.max": "20000"},
        timeout=45,
    )
    r.raise_for_status()
    df = parse_vizier_tsv(r.text)
    df["Target"] = df["Target"].str.strip()
    df["BJD"] = pd.to_numeric(df["BJD"], errors="coerce")
    df = df.dropna(subset=["BJD"]).reset_index(drop=True)
    # Strictly assert NO RV column exists in this metadata table!
    assert list(df.columns) == ["Target", "BJD"], f"Unexpected columns: {list(df.columns)}"
    df.to_parquet(cpath, index=False)
    return df


def enrich_stellar_params(stars: pd.DataFrame) -> pd.DataFrame:
    cpath = DATA / "hades_stellar_params.parquet"
    if cpath.exists():
        return pd.read_parquet(cpath)

    carm = pd.read_parquet(RV_NEON / "data/carmenes_catalog_hz.parquet")
    sc_carm = SkyCoord(carm["ra"].to_numpy() * u.deg, carm["dec"].to_numpy() * u.deg)
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    # Also query Maldonado+2020 HADES stellar parameters (J/A+A/644/A68 or J/A+A/638/A5) + Gaia DR3 fallback
    rows = []
    for s in stars.itertuples():
        sc = SkyCoord(s.ra * u.deg, s.dec * u.deg)
        mass, rad, teff, p_rot, src = np.nan, np.nan, np.nan, np.nan, ""
        # 1) CARMENES catalog (homogeneous Schweitzer+2019 M-dwarf params)
        sep_c = sc.separation(sc_carm).arcsec
        if len(sep_c) and np.min(sep_c) < 60.0:
            c = carm.iloc[int(np.argmin(sep_c))]
            if pd.notna(c["mass"]) and pd.notna(c["teff"]):
                mass = float(c["mass"])
                teff = float(c["teff"])
                rad = float(c["rad"]) if "rad" in c.index and pd.notna(c["rad"]) else (0.95 * mass if mass < 0.7 else mass**0.8)
                p_rot = float(c["p_rot"]) if "p_rot" in c.index and pd.notna(c["p_rot"]) else np.nan
                src = "CARMENES"
        # 2) NEA planet host params
        if not np.isfinite(mass):
            sep_n = sc.separation(sc_nea).arcsec
            hits = np.where(sep_n < 60.0)[0]
            if len(hits):
                sub = nea.iloc[hits]
                if sub["st_mass"].notna().any() and sub["st_teff"].notna().any():
                    mass = float(sub["st_mass"].median())
                    teff = float(sub["st_teff"].median())
                    rad = float(sub["st_rad"].median()) if sub["st_rad"].notna().any() else (0.95 * mass)
                    src = "NEA"
        # 3) VizieR Gaia DR3 (I/355/gaiadr3) -> empirical M-dwarf M_G/Teff relation (Pecaut & Mamajek 2013 / Mann+2019)
        if not np.isfinite(mass):
            try:
                r = requests.get(
                    VIZIER_URL,
                    params={
                        "-source": "I/355/gaiadr3",
                        "-c": f"{s.ra:.6f} {s.dec:+.6f}",
                        "-c.rs": "30",
                        "-out": "Gmag,BP-RP,Plx,Teff",
                        "-out.max": "5",
                    },
                    timeout=20,
                )
                g = parse_vizier_tsv(r.text)
                if len(g):
                    g["Gmag"] = pd.to_numeric(g["Gmag"], errors="coerce")
                    g["Plx"] = pd.to_numeric(g["Plx"], errors="coerce")
                    g["Teff"] = pd.to_numeric(g["Teff"], errors="coerce")
                    g = g.dropna(subset=["Gmag", "Plx"]).sort_values("Gmag")
                    g = g[g["Plx"] > 5.0]
                    if len(g):
                        row_g = g.iloc[0]
                        mg = float(row_g["Gmag"]) + 5.0 * np.log10(float(row_g["Plx"]) / 100.0)
                        # Empirical Pecaut & Mamajek M_G -> Mass/Rad/Teff for M dwarfs (MG ~ 7.5 to 14.5)
                        mg_grid = np.array([7.0, 8.0, 8.8, 9.5, 10.3, 11.1, 12.0, 13.0, 14.2])
                        m_grid = np.array([0.66, 0.59, 0.52, 0.45, 0.36, 0.27, 0.19, 0.14, 0.10])
                        r_grid = np.array([0.64, 0.58, 0.51, 0.44, 0.36, 0.28, 0.21, 0.16, 0.12])
                        t_grid = np.array([4200, 3850, 3680, 3530, 3400, 3270, 3130, 3000, 2850])
                        mass = float(np.interp(mg, mg_grid, m_grid))
                        rad = float(np.interp(mg, mg_grid, r_grid))
                        teff = float(row_g["Teff"]) if pd.notna(row_g["Teff"]) and 2500 < float(row_g["Teff"]) < 5500 else float(np.interp(mg, mg_grid, t_grid))
                        src = "GaiaDR3_MG"
            except Exception:
                pass
            time.sleep(0.15)

        if np.isfinite(mass) and np.isfinite(rad) and np.isfinite(teff):
            pin, pinc, poutc, pout = rve.kopparapu_hz(mass, rad, teff)
        else:
            pin = pinc = poutc = pout = np.nan

        rows.append({
            "Target": str(s.Target).strip(),
            "SName": str(s.SName).strip(),
            "ra": float(s.ra),
            "dec": float(s.dec),
            "Nobs": int(s.Nobs),
            "mass": mass,
            "rad": rad,
            "teff": teff,
            "p_rot_cat": p_rot,
            "param_src": src,
            "p_hz_in_opt": pin,
            "p_hz_in_cons": pinc,
            "p_hz_out_cons": poutc,
            "p_hz_out_opt": pout,
            "carmenes_id": str(s.carmenes_id) if pd.notna(s.carmenes_id) else "",
            "n_carm": int(s.n_carm) if pd.notna(s.n_carm) else 0,
            "cls_n": int(s.cls_n) if pd.notna(s.cls_n) else 0,
            "talor_n": int(s.talor_n) if pd.notna(s.talor_n) else 0,
        })
    out = pd.DataFrame(rows)
    out.to_parquet(cpath, index=False)
    return out


def fetch_hades_ep1_star(target: str, split_bjd: float) -> pd.DataFrame:
    """Server-side Epoch-1-only retrieval from VizieR CfA: BJD < split_bjd.
    Epoch 2 RVs NEVER leave VizieR until after SHA-256 seal!"""
    safe = "".join(c if c.isalnum() else "_" for c in target).strip("_")
    cpath = EP1_DIR / f"{safe}_hades_ep1.csv"
    if cpath.exists():
        df = pd.read_csv(cpath)
        assert float(df["bjd"].max()) < split_bjd + 2400000.0, f"LEAKAGE on {target}!"
        return df

    r = requests.get(
        VIZIER_URL,
        params={
            "-source": "J/A+A/664/A65/hades",
            "Target": target,
            "BJD": f"<{split_bjd - 0.01:.5f}",
            "-out.max": "2000",
        },
        timeout=30,
    )
    r.raise_for_status()
    raw = parse_vizier_tsv(r.text)
    if len(raw) == 0:
        return pd.DataFrame()
    out = pd.DataFrame({
        "bjd": pd.to_numeric(raw["BJD"], errors="coerce") + 2400000.0,
        "rv": pd.to_numeric(raw["RV"], errors="coerce"),
        "err": pd.to_numeric(raw["e_RV"], errors="coerce"),
        "caii": pd.to_numeric(raw["CaII"], errors="coerce"),
        "halpha": pd.to_numeric(raw["Halpha"], errors="coerce"),
        "nai": pd.to_numeric(raw["NaI"], errors="coerce"),
        "hei": pd.to_numeric(raw["HeI"], errors="coerce"),
    }).dropna(subset=["bjd", "rv", "err"]).sort_values("bjd").reset_index(drop=True)
    if len(out):
        # STRICT BLINDNESS ASSERTION
        assert float(out["bjd"].max()) < split_bjd + 2400000.0, f"LEAKAGE DETECTED on {target}!"
        out.to_csv(cpath, index=False)
    time.sleep(0.15)
    return out


def main():
    t0 = time.time()
    print("=== PRONG D: HADES HARPS-N NORTHERN M-DWARF BLIND EPOCH-1 DISCOVERY ===", flush=True)
    stars = pd.read_csv(REPORTS / "hades_harpn_overlap.csv")
    bjd_meta = fetch_hades_bjd_meta_only()
    params = enrich_stellar_params(stars)

    # Check which CLS targets were already used in rv_neon (never consider those blind!)
    neon_cls_used = set()
    p_cls = RV_NEON / "reports/blind_holdout_cls_results.csv"
    if p_cls.exists():
        df_nc = pd.read_csv(p_cls)
        for c in ["star", "cps_name", "carmenes_id"]:
            if c in df_nc.columns:
                neon_cls_used.update(df_nc[c].dropna().astype(str).str.lower().str.replace(" ", "").tolist())

    # Build strict temporal split pool from BJD metadata ONLY
    pool_rows = []
    for p in params.itertuples():
        if not np.isfinite(p.mass) or not np.isfinite(p.p_hz_in_opt):
            continue
        sub_b = bjd_meta[bjd_meta["Target"] == p.Target]["BJD"].to_numpy()
        if len(sub_b) < 36:
            continue
        nights = np.sort(np.unique(np.floor(sub_b + 0.5)))
        if len(nights) < 36:
            continue
        mid = len(nights) // 2
        split_bjd = float(0.5 * (nights[mid - 1] + nights[mid]))
        n1 = int(np.sum(nights < split_bjd))
        n2 = int(np.sum(nights >= split_bjd))
        span1 = float(nights[n1 - 1] - nights[0])
        span2 = float(nights[-1] - nights[n1])
        if n1 < 18 or n2 < 18 or span1 < max(30.0, p.p_hz_in_opt * 1.15):
            continue
        t_clean = p.Target.lower().replace(" ", "")
        cls_untouched = (p.cls_n >= 15) and (t_clean not in neon_cls_used)
        pool_rows.append({
            "Target": p.Target, "SName": p.SName, "ra": p.ra, "dec": p.dec,
            "mass": p.mass, "rad": p.rad, "teff": p.teff, "p_rot_cat": p.p_rot_cat if np.isfinite(p.p_rot_cat) else None,
            "param_src": p.param_src,
            "p_hz_in_opt": p.p_hz_in_opt, "p_hz_in_cons": p.p_hz_in_cons,
            "p_hz_out_cons": p.p_hz_out_cons, "p_hz_out_opt": p.p_hz_out_opt,
            "n_ep1_meta": n1, "n_ep2_meta": n2, "split_bjd": split_bjd,
            "span_ep1_d": span1, "span_ep2_d": span2,
            "talor_n": p.talor_n, "cls_n": p.cls_n, "cls_untouched": bool(cls_untouched),
            "n_carm": p.n_carm, "carmenes_id": p.carmenes_id,
        })

    pool = pd.DataFrame(pool_rows).sort_values("n_ep1_meta", ascending=False).reset_index(drop=True)
    (LOCKS / "prongD_hades_lock.json").write_text(json.dumps({
        "pool_name": "ProngD_HADES_HARPN_Northern_MDwarfs_Disjoint_Temporal_Epochs",
        "n_stars": int(len(pool)),
        "blind_rule": "Split midpoint computed from Target+BJD metadata only. ONLY Epoch 1 (BJD < split_bjd) retrieved server-side from VizieR. Epoch 2 + Tal-Or19 HIRES + untouched CLS remain strictly unretrieved until SHA-256 seal.",
        "stars": pool.to_dict(orient="records"),
    }, indent=2))
    print(f"Locked Prong D HADES HARPS-N pool: {len(pool)} northern M dwarfs (>=36 nights)", flush=True)
    print(pool[["Target", "mass", "teff", "param_src", "n_ep1_meta", "n_ep2_meta", "split_bjd", "span_ep1_d", "talor_n", "cls_n"]].to_string(index=False), flush=True)

    # Known planet loader from 03_prongA_harps_discovery.py
    spec = importlib.util.spec_from_file_location("s03", Path(__file__).resolve().parent / "03_prongA_harps_discovery.py")
    s03 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(s03)
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    peaks = []
    for s in pool.itertuples():
        d = fetch_hades_ep1_star(s.Target, float(s.split_bjd))
        if len(d) < 16:
            continue
        # Nightly bin + 5-MAD outlier clip
        d["night"] = np.floor(d["bjd"] - 2400000.0 + 0.5).astype(int)
        d = d[d["err"] > 0].copy()
        med = float(d["rv"].median())
        mad = 1.4826 * float(np.median(np.abs(d["rv"] - med)))
        d = d[np.abs(d["rv"] - med) <= max(5.0 * mad, 30.0)].copy()
        rows_b = []
        for ng, g in d.groupby("night"):
            w = 1.0 / np.maximum(g["err"].to_numpy(), 0.1)**2
            ws = float(np.sum(w))
            rows_b.append({
                "bjd": float(np.sum(w * g["bjd"].to_numpy()) / ws),
                "rv": float(np.sum(w * g["rv"].to_numpy()) / ws),
                "err": float(1.0 / np.sqrt(ws)),
                "caii": float(g["caii"].mean()) if g["caii"].notna().any() else np.nan,
                "halpha": float(g["halpha"].mean()) if g["halpha"].notna().any() else np.nan,
                "nai": float(g["nai"].mean()) if g["nai"].notna().any() else np.nan,
                "hei": float(g["hei"].mean()) if g["hei"].notna().any() else np.nan,
                "group": "HADES_EP1",
            })
        d = pd.DataFrame(rows_b).sort_values("bjd").reset_index(drop=True)
        if len(d) < 16:
            continue
        d["rv"] = d["rv"] - d["rv"].median()

        t_ref = float(d["bjd"].mean())
        t_rel = d["bjd"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        if span < max(25.0, s.p_hz_in_opt * 1.15):
            continue

        known_p = s03.get_known_periods(s.ra, s.dec, [s.Target, s.SName], nea, sc_nea, span)
        X0 = rve.build_X0(d, t_ref, known_p)
        if len(d) <= X0.shape[1] + 5:
            continue
        y = d["rv"].to_numpy()
        err = d["err"].to_numpy()
        ll0, sj0, b0, _ = rve.fit_profile_jitter_loglik(y, err, X0)

        p_lo = max(2.0, s.p_hz_in_opt * 0.90)
        p_hi = min(s.p_hz_out_opt * 1.10, 0.85 * span)
        if p_hi <= p_lo * 1.05:
            continue
        freqs = np.arange(1.0 / p_hi, 1.0 / p_lo, 1.0 / (10.0 * span))

        res_w = rve.vectorized_gls(t_rel, y, err, X0, freqs, sj0)
        if res_w is None:
            continue

        gp0 = rve.fit_gp_model(t_rel, y, err, X0) if len(d) >= 22 else None
        res_gp = None
        if gp0 is not None and (gp0["ll"] - ll0) > 2.0:
            res_gp = rve.gp_whitened_periodogram(t_rel, y, err, X0, freqs, gp0["params"])

        # Gather top peaks from both white and GP-whitened periodograms
        cand_list = []
        for mode, res_obj, col_k in [("white", res_w, "dlnl_t"), ("gp", res_gp, "dlnl_gp")]:
            if res_obj is None:
                continue
            dlnl_arr = res_obj[col_k]
            order = np.argsort(dlnl_arr)[::-1]
            picked = []
            for idx in order:
                if dlnl_arr[idx] < 6.0:
                    break
                f0 = float(freqs[idx])
                if any(abs(f0 - pf) < 1.5 / span for pf in picked):
                    continue
                picked.append(f0)
                cand_list.append((mode, 1.0 / f0, float(dlnl_arr[idx])))
                if len(picked) >= 2:
                    break

        seen_f = []
        for mode, p_init, _ in cand_list:
            f_init = 1.0 / p_init
            if any(abs(f_init - sf) < 1.2 / span for sf in seen_f):
                continue
            seen_f.append(f_init)

            f_fine = np.linspace(max(1e-4, f_init - 2.0 / span), f_init + 2.0 / span, 241)
            res_f = rve.vectorized_gls(t_rel, y, err, X0, f_fine, sj0)
            bidx = int(np.argmax(res_f["dlnl_t"]))
            pk = float(1.0 / f_fine[bidx])
            w = 2.0 * np.pi / pk
            X1 = np.column_stack([X0, np.cos(w * t_rel), np.sin(w * t_rel)])
            ll1, sj1, b1, cov1 = rve.fit_profile_jitter_loglik(y, err, X1)
            dlnl_jit = float(ll1 - ll0)
            K_w = float(np.hypot(b1[-2], b1[-1]))

            # Exact joint GP + planet check
            dlnl_gp = dlnl_jit
            K_gp = K_w
            if gp0 is not None:
                gp1 = rve.fit_gp_model(t_rel, y, err, X1)
                if gp1 is not None:
                    dlnl_gp = float(gp1["ll"] - gp0["ll"])
                    K_gp = float(np.hypot(gp1["beta"][-2], gp1["beta"][-1]))
            if max(dlnl_jit, dlnl_gp) < 6.5:
                continue

            # Simultaneous activity vetting (CaII, Halpha, NaI, HeI)
            mc, mp = "", 1.0
            det_cols = []
            for col in ["caii", "halpha", "nai", "hei"]:
                if col in d.columns and d[col].notna().sum() >= 12:
                    m = d[col].notna().to_numpy()
                    cvals = d.loc[m, col].to_numpy(dtype=float)
                    tm = t_rel[m]
                    cvals = cvals - np.mean(cvals)
                    if np.std(cvals) > 0:
                        A = np.column_stack([np.ones(len(tm)), np.cos(w * tm), np.sin(w * tm)])
                        bb, _, _, _ = np.linalg.lstsq(A, cvals, rcond=None)
                        r2 = 1.0 - np.sum((cvals - A @ bb)**2) / np.sum(cvals**2)
                        F = (r2 / 2.0) / max((1.0 - r2) / (len(tm) - 3), 1e-12)
                        pv = float(stats.f.sf(F, 2, len(tm) - 3))
                        if pv < mp:
                            mp, mc = pv, col
                    if d[col].notna().sum() >= 0.8 * len(d):
                        det_cols.append(col)

            # Linear activity detrended dlnL
            dlnl_det = dlnl_jit
            if det_cols:
                m_det = np.ones(len(d), dtype=bool)
                for col in det_cols:
                    m_det &= np.isfinite(d[col].to_numpy())
                if np.sum(m_det) >= X0.shape[1] + len(det_cols) + 5:
                    Z = np.column_stack([(d.loc[m_det, c].to_numpy() - d.loc[m_det, c].mean()) / max(d.loc[m_det, c].std(), 1e-9) for c in det_cols])
                    X0d = np.column_stack([X0[m_det], Z])
                    X1d = np.column_stack([X0d, np.cos(w * t_rel[m_det]), np.sin(w * t_rel[m_det])])
                    l0d, _, _, _ = rve.fit_profile_jitter_loglik(y[m_det], err[m_det], X0d)
                    l1d, _, _, _ = rve.fit_profile_jitter_loglik(y[m_det], err[m_det], X1d)
                    dlnl_det = float(l1d - l0d)

            # LOO-3 and half-split phase coherence
            res0 = y - X0 @ b0
            keep = np.argsort(np.abs(res0))[:-3] if len(d) > 20 else np.arange(len(d))
            l0_l, _, _, _ = rve.fit_profile_jitter_loglik(y[keep], err[keep], X0[keep])
            l1_l, _, _, _ = rve.fit_profile_jitter_loglik(y[keep], err[keep], X1[keep])
            dlnl_loo3 = float(l1_l - l0_l)

            mid = len(d) // 2
            cos_h = np.nan
            if mid >= 8:
                try:
                    _, _, bh1, _ = rve.fit_profile_jitter_loglik(y[:mid], err[:mid], np.column_stack([np.ones(mid), np.cos(w * t_rel[:mid]), np.sin(w * t_rel[:mid])]))
                    _, _, bh2, _ = rve.fit_profile_jitter_loglik(y[mid:], err[mid:], np.column_stack([np.ones(len(d)-mid), np.cos(w * t_rel[mid:]), np.sin(w * t_rel[mid:])]))
                    v1 = bh1[-2:]; v2 = bh2[-2:]
                    cos_h = float(np.dot(v1, v2) / max(np.linalg.norm(v1) * np.linalg.norm(v2), 1e-12))
                except Exception:
                    pass

            in_opt = (s.p_hz_in_opt <= pk <= s.p_hz_out_opt)
            in_cons = (s.p_hz_in_cons <= pk <= s.p_hz_out_cons)
            K_use = K_gp if mode == "gp" else K_w
            msini = rve.rv_amp_to_mearth(K_use, pk, s.mass)
            kflag = rve.is_known_or_alias(pk, span, known_p)
            aflag = rve.check_common_alias(pk)

            rec = {
                "Target": s.Target, "SName": s.SName, "ra": s.ra, "dec": s.dec,
                "mass": s.mass, "teff": s.teff, "p_rot_cat": s.p_rot_cat,
                "n_ep1": len(d), "n_ep2_meta": s.n_ep2_meta, "split_bjd": s.split_bjd,
                "span_ep1_d": span, "mode": mode, "P_cand": pk,
                "in_opt_hz": in_opt, "in_cons_hz": in_cons, "msini_me": msini,
                "known_flag": kflag, "alias_flag": aflag, "known_p": str([round(x, 3) for x in known_p]),
                "K_ms": K_w, "K_gp_ms": K_gp, "dlnl_jit": dlnl_jit, "dlnl_detrend": dlnl_det,
                "dlnl_gp": dlnl_gp, "dlnl_loo3": dlnl_loo3, "min_act_col": mc, "min_act_p": mp,
                "half_cos_dphi": cos_h, "sj0": sj0, "sj1": sj1,
                "gp_per": gp0["period_gp"] if gp0 else np.nan,
                "talor_n": s.talor_n, "cls_n": s.cls_n, "cls_untouched": s.cls_untouched, "n_carm": s.n_carm,
            }
            peaks.append(rec)
            if in_opt and kflag == "" and aflag == "" and msini <= 10.5 and max(dlnl_jit, dlnl_gp) >= 7.0:
                print(
                    f"  [HADES-{mode:5s}] {s.Target:14s} (n1={len(d):2d} n2={s.n_ep2_meta:2d}) | P={pk:6.2f}d ({'CONS' if in_cons else 'OPT '}) M={msini:4.2f}Me K={K_use:4.2f} "
                    f"| dlnL_w={dlnl_jit:5.1f} det={dlnl_det:5.1f} GP={dlnl_gp:5.1f} loo3={dlnl_loo3:5.1f} | act_p={mp:.4f}({mc}) cos={cos_h:+.2f} | TalOr={s.talor_n} CLS={s.cls_n}",
                    flush=True,
                )

    df_out = pd.DataFrame(peaks).sort_values("dlnl_gp", ascending=False) if peaks else pd.DataFrame()
    df_out.to_csv(REPORTS / "prongD_hades_ep1_peaks.csv", index=False)
    print(f"\nProng D HADES Epoch-1 discovery complete in {time.time()-t0:.1f}s -> {len(df_out)} peaks saved.", flush=True)


if __name__ == "__main__":
    main()
