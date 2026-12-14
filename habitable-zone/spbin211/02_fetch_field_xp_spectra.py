#!/usr/bin/env python3
"""Step 2: Fetch public anonymous static Gaia DR3 I/355/xpsample spectra for field stars.

Uses VizieR CfA (vizier.cfa.harvard.edu) I/355/xpsample (zero ESA DataLink, zero gaiaxpy).
Paced strictly <= 1.2 requests/s (minimum 0.85 s interval).
Target EPIC 211904757 (660995883467817472) is strictly forbidden in this script
(must remain blinded until FROZEN_PROTOCOL.json is checksummed).
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from spbin_loader import load_spbin, sha256_file

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent
DATA_DIR = OUT / "data"
CACHE_DIR = DATA_DIR / "xp_cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

TARGET_SID = 660995883467817472
VIZIER_URLS = [
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
]
MIN_INTERVAL_S = 0.85  # <= 1.18 req/s (< 1.5 req/s hard cap)

# Exact constants from audited spbin/fetch.py lines 14-17
ZERO_JY = np.array([1594.0, 1024.0, 666.7, 309.540, 171.787], dtype=float)
TRAINING_SCALE = np.array([0.98523, 0.98566, 0.99105, 1.0, 1.0], dtype=float)
C_M_S = 299792458.0


def mag_to_spbin_flambda(mags: np.ndarray, errs: np.ndarray, wave_um: np.ndarray):
    """Exact replica of spbin.fetch._photometry flux/error conversion."""
    jy = ZERO_JY * 10.0 ** (-0.4 * mags)
    flux = jy * C_M_S * 10.0 / (wave_um * 1000.0) ** 2 * TRAINING_SCALE
    err = flux * np.log(10.0) / 2.5 * errs
    return flux, err


def parse_xpsample_tsv(text: str, sid: int, w61_nm: np.ndarray):
    """Extract exact 61 wavelengths (392..992 nm step 10 nm) in 1e-18 W m^-2 nm^-1."""
    sid_str = str(sid)
    w_map = {}
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 4:
            continue
        if parts[0].strip() != sid_str:
            continue
        try:
            lam = int(round(float(parts[1])))
            fl = float(parts[2]) * 1e18
            efl = float(parts[3]) * 1e18
        except ValueError:
            continue
        w_map[lam] = (fl, efl)

    flux = np.full(61, np.nan, dtype=float)
    err = np.full(61, np.nan, dtype=float)
    for i, w in enumerate(w61_nm):
        if int(w) in w_map:
            flux[i], err[i] = w_map[int(w)]
    valid = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    return flux, err, valid, len(w_map)


def fetch_vizier_xpsample(session: requests.Session, sid: int, ra: float | None, dec: float | None,
                          last_req_ref: list[float]) -> tuple[str, int, int]:
    """Fetch static I/355/xpsample with pacing <= 1.18 req/s using fast spatial index + exact Source filter."""
    nbytes = 0
    nreq = 0
    last_err = None
    for attempt in range(4):
        url = VIZIER_URLS[0]
        dt = time.monotonic() - last_req_ref[0]
        if dt < MIN_INTERVAL_S:
            time.sleep(MIN_INTERVAL_S - dt)
        last_req_ref[0] = time.monotonic()
        params = {
            "-source": "I/355/xpsample",
            "-out": "Source,lambda,Flux,e_Flux",
            "-out.max": "1500",
        }
        if ra is not None and dec is not None and np.isfinite(ra) and np.isfinite(dec):
            params["-c"] = f"{float(ra):.6f} {float(dec):+.6f}"
            params["-c.rs"] = "2.5"
        else:
            params["Source"] = f"={sid}"
        try:
            r = session.get(url, params=params, timeout=20)
            nreq += 1
            nbytes += len(r.content)
            r.raise_for_status()
            txt = r.text
            if "QUERY_STATUS=ERROR" in txt or "STDB_ERR" in txt:
                last_err = f"vizier_db_error({url})"
                time.sleep(1.5 * (attempt + 1))
                continue
            return txt, nbytes, nreq
        except Exception as exc:
            last_err = f"{url}: {exc}"
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed fetching I/355/xpsample for {sid}: {last_err}")


def verify_against_fixture(session: requests.Session, w61_nm: np.ndarray, phot_wave_um: np.ndarray, last_req_ref: list[float]) -> dict:
    """Verify VizieR I/355/xpsample + photometry conversion against bundled spbin fixture."""
    fix_sid = 1916454200349735680
    fix_path = OUT / "vendor/spbin/tests/fixtures/gaia_dr3_1916454200349735680.npz"
    fix = np.load(fix_path, allow_pickle=False)
    meta = json.loads(str(fix["metadata"]))
    cache_file = CACHE_DIR / f"xp_{fix_sid}.tsv"
    if cache_file.exists() and "QUERY_STATUS=ERROR" not in cache_file.read_text():
        text = cache_file.read_text()
        nbytes, nreq = 0, 0
    else:
        text, nbytes, nreq = fetch_vizier_xpsample(session, fix_sid, meta.get("ra"), meta.get("dec"), last_req_ref)
        cache_file.write_text(text)

    fl, ef, val, n_tot = parse_xpsample_tsv(text, fix_sid, w61_nm)
    rel_f = (fl - fix["flux"][:61]) / fix["flux"][:61]
    rel_e = (ef - fix["error"][:61]) / fix["error"][:61]

    # Also verify J/H/Ks conversion against fixture metadata
    meta = json.loads(str(fix["metadata"]))
    tm = meta["2MASS"][0]
    mags = np.array([tm["j_m"], tm["h_m"], tm["ks_m"], np.nan, np.nan], dtype=float)
    errs = np.array([tm["j_msigcom"], tm["h_msigcom"], tm["ks_msigcom"], np.nan, np.nan], dtype=float)
    pf, pe = mag_to_spbin_flambda(mags, errs, phot_wave_um)
    phot_rel_f = (pf[:3] - fix["flux"][61:64]) / fix["flux"][61:64]
    phot_rel_e = (pe[:3] - fix["error"][61:64]) / fix["error"][61:64]

    res = {
        "fixture_sid": fix_sid,
        "xp_n_matched_61": int(val.sum()),
        "xp_flux_med_rel_diff": float(np.median(rel_f)),
        "xp_flux_max_abs_rel_diff": float(np.max(np.abs(rel_f))),
        "xp_err_med_rel_diff": float(np.median(rel_e)),
        "xp_err_max_abs_rel_diff": float(np.max(np.abs(rel_e))),
        "phot_jhk_flux_max_abs_rel_diff": float(np.max(np.abs(phot_rel_f))),
        "phot_jhk_err_max_abs_rel_diff": float(np.max(np.abs(phot_rel_e))),
        "bytes_downloaded": nbytes,
    }
    print("Fixture cross-check:", json.dumps(res, indent=2))
    assert res["xp_n_matched_61"] == 61 and res["xp_flux_max_abs_rel_diff"] < 1e-4
    assert res["phot_jhk_flux_max_abs_rel_diff"] < 1e-6
    return res


def main():
    mods = load_spbin()
    m = mods["model"].StellarModel()
    w61_nm = np.round(m.wavelength_um[:61] * 1000.0).astype(int)
    phot_wave_um = m.wavelength_um[61:66].astype(float)
    spx_wave_spbin = m.wavelength_um[66:].astype(float)

    df = pd.read_csv(DATA_DIR / "field_sample_catalog.csv")
    assert TARGET_SID not in set(df["source_id"].astype(int)), "Target strictly forbidden before freeze!"

    session = requests.Session()
    session.headers["User-Agent"] = "spbin211-research-audit/1.0"

    t0 = time.monotonic()
    last_req_ref = [0.0]
    fix_check = verify_against_fixture(session, w61_nm, phot_wave_um, last_req_ref)

    total_bytes = fix_check["bytes_downloaded"]
    n_http = 1 if total_bytes > 0 else 0

    n_stars = len(df)
    flux_all = np.full((n_stars, 168), np.nan, dtype=float)
    err_all = np.full((n_stars, 168), np.nan, dtype=float)
    mask_all = np.zeros((n_stars, 168), dtype=bool)
    xp_status = []
    failures = []

    # Load local coadded spxl2 control spectra (strictly read-only, static coadds only)
    spx_npz = np.load(ROOT / "spxl2/results/control_spectra_l2.npz", allow_pickle=True)
    spx_sid_map = {int(s): idx for idx, s in enumerate(spx_npz["source_ids"])}
    spx_flux_mjy = spx_npz["flux_wmean_mjy"]
    spx_err_formal = spx_npz["err_formal_mjy"]
    spx_err_cons = spx_npz["err_cons_mjy"]
    spx_wave_l2 = spx_npz["wave_um"].astype(float)
    # Jy -> 1e-18 W m^-2 nm^-1 using exact spbin/spherex.py line 39 formula
    # (1 mJy = 1e-3 Jy; evaluate at spbin nominal wavelengths for exact unit consistency)
    spx_factor = C_M_S * 1e-5 / (spx_wave_spbin**2) * 1e-3

    # Also load spxl2 active 81-channel mask from target_spectrum_table.csv (wavelength-grid metadata only)
    spx_grid_meta = pd.read_csv(ROOT / "spxl2/results/target_spectrum_table.csv", usecols=["chan102", "detector", "wave_um", "is_active"])
    spx_active_mask = spx_grid_meta["is_active"].astype(bool).values

    for i, row in df.iterrows():
        sid = int(row["source_id"])
        cache_file = CACHE_DIR / f"xp_{sid}.tsv"
        if cache_file.exists() and "QUERY_STATUS=ERROR" not in cache_file.read_text():
            text = cache_file.read_text()
        else:
            try:
                ra_v = row["ra"] if pd.notna(row.get("ra")) else row.get("ra_gaia")
                dec_v = row["dec"] if pd.notna(row.get("dec")) else row.get("dec_gaia")
                text, nb, nr = fetch_vizier_xpsample(session, sid, ra_v, dec_v, last_req_ref)
                total_bytes += nb
                n_http += nr
                fl_chk, ef_chk, val_chk, _ = parse_xpsample_tsv(text, sid, w61_nm)
                if val_chk.sum() >= 55:
                    cache_file.write_text(text)
            except Exception as exc:
                failures.append({"source_id": sid, "reason": f"http_error: {exc}"})
                xp_status.append("http_error")
                continue

        fl, ef, val, n_raw = parse_xpsample_tsv(text, sid, w61_nm)
        if val.sum() < 55:
            failures.append({"source_id": sid, "reason": f"incomplete_xp: {int(val.sum())}/61 (raw={n_raw})"})
            xp_status.append(f"incomplete_{int(val.sum())}")
        else:
            xp_status.append("ok")
        flux_all[i, :61] = fl
        err_all[i, :61] = ef
        mask_all[i, :61] = val

        # Broadband 2MASS + AllWISE using Gaia-linked magnitudes (matching spbin.fetch)
        mags = np.array([row["gaia_j_m"], row["gaia_h_m"], row["gaia_ks_m"],
                         row["gaia_w1_m"], row["gaia_w2_m"]], dtype=float)
        errs = np.array([row["gaia_j_err"], row["gaia_h_err"], row["gaia_ks_err"],
                         row["gaia_w1_err"], row["gaia_w2_err"]], dtype=float)
        pf, pe = mag_to_spbin_flambda(mags, errs, phot_wave_um)
        flux_all[i, 61:66] = pf
        err_all[i, 61:66] = pe
        mask_all[i, 61:64] = bool(row["spbin_tmass_ok"]) & np.isfinite(pf[:3]) & np.isfinite(pe[:3]) & (pe[:3] > 0)
        mask_all[i, 64:66] = bool(row["spbin_wise_ok"]) & np.isfinite(pf[3:5]) & np.isfinite(pe[3:5]) & (pe[3:5] > 0)

        # Attach coadded spxl2 SPHEREx if this star is in spxl2 controls
        if sid in spx_sid_map:
            k = spx_sid_map[sid]
            sf = spx_flux_mjy[k] * spx_factor
            se = spx_err_cons[k] * spx_factor
            s_ok = np.isfinite(sf) & np.isfinite(se) & (se > 0)
            flux_all[i, 66:] = sf
            err_all[i, 66:] = se
            mask_all[i, 66:] = s_ok

        if (i + 1) % 10 == 0 or (i + 1) == n_stars:
            elapsed = time.monotonic() - t0
            rate = n_http / max(elapsed, 1e-3)
            print(f"Progress: {i+1}/{n_stars} | http={n_http} | rate={rate:.2f} req/s | net={total_bytes/1e6:.2f} MB | fail={len(failures)}", flush=True)

    df["xp_fetch_status"] = xp_status
    df["n_xp_valid"] = mask_all[:, :61].sum(axis=1)
    df["n_phot_valid"] = mask_all[:, 61:66].sum(axis=1)
    df["n_spx_valid"] = mask_all[:, 66:].sum(axis=1)
    df.to_csv(DATA_DIR / "field_sample_with_status.csv", index=False)

    np.savez_compressed(
        DATA_DIR / "field_seds.npz",
        source_id=df["source_id"].values.astype(np.int64),
        split=df["split"].values.astype("U32"),
        pool=df["pool"].values.astype("U48"),
        parallax_mas=df["parallax_tap"].fillna(df["parallax"]).values.astype(float),
        parallax_error_mas=df["parallax_error_tap"].fillna(df["parallax_error"]).values.astype(float),
        phot_g_mean_mag=df["phot_g_mean_mag_tap"].fillna(df["phot_g_mean_mag"]).values.astype(float),
        bp_rp=df["bp_rp"].values.astype(float),
        M_Ks=df["M_Ks"].values.astype(float),
        teff_lamost=df["teff"].values.astype(float),
        mh_lamost=df["m_h"].values.astype(float),
        flux=flux_all,
        error=err_all,
        mask=mask_all,
        spx_active_mask=spx_active_mask,
        wavelength_um=m.wavelength_um.astype(float),
    )

    elapsed = time.monotonic() - t0
    manifest = {
        "utc_completed": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "archive_source": "VizieR CfA I/355/xpsample (static Gaia DR3 mean sampled XP; zero ESA DataLink)",
        "fixture_verification": fix_check,
        "n_stars_attempted": int(n_stars),
        "n_xp_ok": int(sum(s == "ok" for s in xp_status)),
        "n_failures": len(failures),
        "failures": failures,
        "n_http_requests": n_http,
        "total_bytes_downloaded": int(total_bytes),
        "elapsed_s": round(elapsed, 2),
        "avg_req_per_s": round(n_http / max(elapsed, 1e-3), 3),
        "field_seds_sha256": sha256_file(DATA_DIR / "field_seds.npz"),
        "catalog_sha256": sha256_file(DATA_DIR / "field_sample_with_status.csv"),
    }
    with open(DATA_DIR / "field_fetch_manifest.json", "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"Done! Saved field_seds.npz ({manifest['n_xp_ok']}/{n_stars} ok, {len(failures)} failures, {total_bytes/1e6:.2f} MB).")


if __name__ == "__main__":
    main()
