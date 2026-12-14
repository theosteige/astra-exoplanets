#!/usr/bin/env python3
"""Independent verification suite for ./twin211/ code, physics, and output integrity.

Checks:
  1. Exact agreement of kepler_rvs.deltat_sec_days with src/epic211_eclipse.py:deltat.
  2. Exact Keplerian velocity symmetries (e=0 circular limit, sign flip, omega+180).
  3. Direct vector GLS vs GramGLSEngine accuracy on eccentric SB2 orbits.
  4. Output schema, non-NaN integrity, disk footprint (<70 MB), free space (>12 GiB),
     and SHA256SUMS.txt verification (when present).
"""
from __future__ import annotations

import hashlib
import json
import shutil
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular

TWIN_DIR = Path(__file__).resolve().parent
ROOT = TWIN_DIR.parent
sys.path.insert(0, str(TWIN_DIR))
import kepler_rvs as kr


def deltat_ref_from_eclipse_py(p: float, e: float, arg: float) -> float:
    """Exact copy of formula in src/epic211_eclipse.py lines 12-17 for verification."""
    def mean(f):
        E = 2.0 * np.arctan2(np.sqrt(1.0 - e) * np.sin(f / 2.0), np.sqrt(1.0 + e) * np.cos(f / 2.0))
        return E - e * np.sin(E)
    w = np.radians(arg)
    return float(p * ((mean(1.5 * np.pi - w) - mean(0.5 * np.pi - w)) % (2.0 * np.pi) / (2.0 * np.pi) - 0.5))


def main():
    print("=== 1. Verifying Keplerian timing formula vs src/epic211_eclipse.py ===")
    rng = np.random.default_rng(42)
    for _ in range(50):
        e = float(rng.uniform(0.0, 0.96))
        w = float(rng.uniform(0.0, 360.0))
        d1 = kr.deltat_sec_days(e, w, kr.P_BIN_REF)
        d2 = deltat_ref_from_eclipse_py(kr.P_BIN_REF, e, w)
        assert abs(d1 - d2) < 1e-13, f"Mismatch at e={e}, w={w}: {d1} vs {d2}"
    for e in [0.0, 0.2, 0.5, 0.9, 0.95]:
        assert abs(kr.deltat_sec_days(e, 90.0)) < 1e-12
        assert abs(kr.deltat_sec_days(e, 270.0)) < 1e-12
    print("  PASS: Exact timing agreement (<1e-13 d) across 50 random (e, omega) and exact zeros at 90/270 deg.")

    print("=== 2. Verifying Keplerian velocity symmetries & sign conventions ===")
    t_test = kr.T0_BJD_REF + np.linspace(0.0, kr.P_BIN_REF, 25)
    # Circular e=0: sign=+1 -> dv1 proportional to -sin(2*pi*(t-t0)/P_bin), sign=-1 -> +sin(...)
    dv1_p, dv2_p, sini_p = kr.kepler_component_velocities(t_test, 0.227, 0.227, 0.0, 90.0, sign=+1)
    dv1_m, dv2_m, sini_m = kr.kepler_component_velocities(t_test, 0.227, 0.227, 0.0, 90.0, sign=-1)
    assert np.allclose(dv1_p, -dv2_p, atol=1e-12)
    assert np.allclose(dv1_p, -dv1_m, atol=1e-12)
    assert abs(dv1_p[0]) < 1e-12  # zero RV offset at conjunction T0
    # Eccentric e=0.7, w=90, sign=+1 equals e=0.7, w=270, sign=-1 for q=1!
    a1, a2, _ = kr.kepler_component_velocities(t_test, 0.227, 0.227, 0.7, 90.0, sign=+1)
    b1, b2, _ = kr.kepler_component_velocities(t_test, 0.227, 0.227, 0.7, 270.0, sign=-1)
    assert np.allclose(a1, -b1, atol=1e-10)
    print("  PASS: Circular limit, sign flip, and eccentric (w+180, -sign) symmetries verified.")

    print("=== 3. Verifying GramGLSEngine vs direct vector GLS on actual Gaia RVS spectra ===")
    data = kr.load_rvs_dataset(ROOT)
    wh = kr.build_epoch_whitening(data["wl"], data["F"], data["masks"], data["sig_emp"], cov_mode="nom", poly_deg=1)
    tw, tf = kr.build_rvs_template(data["wl_hi"], data["fl_3500_m05"], data["fl_3500_m00"], feh=-0.41, R_eff=11500.0, vsini_kms=0.0)
    eng = kr.GramGLSEngine(wh, tw, tf)
    dv1, dv2, _ = kr.kepler_component_velocities(data["t_bjd"], 0.227, 0.227, 0.65, 90.0, sign=+1)
    v1, v2 = -60.5 + dv1, -60.5 + dv2
    c_fa, c_fx, a_g = eng.eval_batch_both(v1[None, :], v2[None, :], qL=1.0)
    yy = yd = dd = fx = 0.0
    for i in range(24):
        w_i = wh["w_list"][i]
        d = 0.5 * (np.interp(w_i / (1 + v1[i] / kr.C_KMS), tw, tf) + np.interp(w_i / (1 + v2[i] / kr.C_KMS), tw, tf)) - 1.0
        dw = solve_triangular(wh["chols"][i], d, lower=True)
        dp = dw - wh["Qs"][i] @ (wh["Qs"][i].T @ dw)
        yp = wh["yp_list"][i]
        yy += float(np.dot(yp, yp))
        yd += float(np.dot(yp, dp))
        dd += float(np.dot(dp, dp))
        fx += float(np.dot(yp - dp, yp - dp))
    a_d = np.clip(yd / dd, 0.65, 1.35)
    c_fa_d = yy - 2 * a_d * yd + a_d * a_d * dd
    assert abs(c_fa[0] - c_fa_d) < 0.02 and abs(c_fx[0] - fx) < 0.02
    print(f"  PASS: Direct vs Gram diff freeA={abs(c_fa[0]-c_fa_d):.4f}, fixA={abs(c_fx[0]-fx):.4f} (<0.02 on chi2~20580).")

    print("=== 4. Checking deliverables, disk budget (<70 MB), free space (>12 GiB), & checksums ===")
    req_files = [
        "kepler_rvs.py", "run_twin_analysis.py", "report.md",
        "results/eccentric_spectral_surface.csv.gz",
        "results/full_2d_ew_surface.csv.gz",
        "results/conditional_envelopes.csv",
        "results/sensitivity_and_leaveout.csv",
        "results/injections_and_nulls.csv",
        "results/triceratops_twins_audit.csv",
        "results/twin211_summary.json",
        "figures/fig1_eccentric_2d_map.png",
        "figures/fig2_timing_corridor_envelopes.png",
        "figures/fig3_sensitivity_leaveout_mc.png",
    ]
    for rel in req_files:
        p = TWIN_DIR / rel
        assert p.exists() and p.stat().st_size > 0, f"Missing or empty deliverable: {rel}"

    # Verify summary JSON & surface integrity
    summ = json.loads((TWIN_DIR / "results" / "twin211_summary.json").read_text())
    assert summ["peak_rss_mb"] < 1126.4, f"Peak RSS exceeded 1.1 GiB: {summ['peak_rss_mb']} MB"
    surf = pd.read_csv(TWIN_DIR / "results" / "eccentric_spectral_surface.csv.gz")
    assert len(surf) > 5000 and surf["lnLR_nom_prof"].notna().all()

    total_bytes = sum(p.stat().st_size for p in TWIN_DIR.rglob("*") if p.is_file())
    total_mb = total_bytes / (1024.0 * 1024.0)
    free_gib = shutil.disk_usage(TWIN_DIR).free / (1024.0**3)
    assert total_mb < 70.0, f"Persistent disk exceeded 70 MB: {total_mb:.2f} MB"
    assert free_gib > 12.0, f"Free disk below 12 GiB: {free_gib:.2f} GiB"
    print(f"  PASS: Persistent size = {total_mb:.2f} MB (<70 MB), Free disk = {free_gib:.2f} GiB (>12 GiB), Peak RSS = {summ['peak_rss_mb']} MB (<1126 MB).")

    sha_file = TWIN_DIR / "SHA256SUMS.txt"
    if sha_file.exists():
        n_ok = 0
        for line in sha_file.read_text().splitlines():
            if not line.strip():
                continue
            expected, rel = line.split(None, 1)
            actual = hashlib.sha256((TWIN_DIR / rel.strip()).read_bytes()).hexdigest()
            assert actual == expected, f"Checksum mismatch for {rel}"
            n_ok += 1
        print(f"  PASS: Verified {n_ok} SHA-256 checksums in SHA256SUMS.txt.")


if __name__ == "__main__":
    main()
