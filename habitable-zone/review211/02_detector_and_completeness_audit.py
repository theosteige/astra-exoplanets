"""Audit of Gaia AF LSF color coverage, residual bias, null tails, angular
completeness, and outer-window (0.60"-1.20") sensitivity cutoff.

Uses strictly the existing frozen LSF model (lsf_full_all.npy) and cached
control/target tables in read-only mode. Writes outputs strictly under ./review211/.
"""
import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd

from epic211_binary import pa_grid, primary, project, setup
from epic211_lsf import START, dates, ev, getcoeff, modelpath
from epic211_recovery import direction, inject, split
from epic211_windows import GID, offsets, params, read_img

TOP = Path(__file__).resolve().parents[1]
IMG = TOP / "reports/epic211904757/gaia_images"
DET = IMG / "detector"
OUT = TOP / "review211"


def audit_color_coverage_and_null():
    cc = pd.read_csv(IMG / "control_catalog.csv", keep_default_na=False, na_values=[""])
    tr = cc[cc.case == "train"]
    nu_t = float(cc.loc[cc.case == "target", "nu_eff_used_in_astrometry"].iloc[0])
    bprp_t = float(cc.loc[cc.case == "target", "bp_rp"].iloc[0])

    # Check how many training windows (accepted, full & date>330) are as red as target
    d_tr = read_img("train")
    ok_tr = d_tr["full"] & (dates(d_tr) > START)
    d_tr = d_tr[ok_tr]
    nu_map = cc.set_index("source_id")["nu_eff_used_in_astrometry"]
    w_nu = nu_map.loc[d_tr["sid"]].to_numpy()
    # Per-detector red window counts
    det_red = pd.Series(d_tr["det"][w_nu <= nu_t]).value_counts()

    color_stats = {
        "target_nu_eff": nu_t,
        "target_bp_rp": bprp_t,
        "train_n_stars": int(len(tr)),
        "train_nu_min": float(tr["nu_eff_used_in_astrometry"].min()),
        "train_nu_q01": float(tr["nu_eff_used_in_astrometry"].quantile(0.01)),
        "train_nu_q05": float(tr["nu_eff_used_in_astrometry"].quantile(0.05)),
        "train_nu_median": float(tr["nu_eff_used_in_astrometry"].median()),
        "train_n_stars_le_target_nu": int((tr["nu_eff_used_in_astrometry"] <= nu_t).sum()),
        "train_frac_stars_le_target_nu": float((tr["nu_eff_used_in_astrometry"] <= nu_t).mean()),
        "train_n_stars_le_1p28": int((tr["nu_eff_used_in_astrometry"] <= 1.28).sum()),
        "train_n_stars_le_1p25": int((tr["nu_eff_used_in_astrometry"] <= 1.25).sum()),
        "train_total_accepted_windows": int(len(d_tr)),
        "train_red_windows_le_target_nu": int((w_nu <= nu_t).sum()),
        "train_red_windows_per_ccd_median": float(det_red.reindex(range(126), fill_value=0).median()),
        "train_red_windows_per_ccd_min": int(det_red.reindex(range(126), fill_value=0).min()),
        "train_ccds_with_lt_30_red_windows": int((det_red.reindex(range(126), fill_value=0) < 30).sum()),
    }
    print("=== Training Color Coverage ===")
    for k, v in color_stats.items():
        print(f"  {k}: {v}")

    # Null cohort false-positive rates & color trend
    null_stats = {}
    for kind in ("full", "simple", "wide"):
        df = pd.read_csv(DET / f"null_{kind}.csv")
        pos = df[df.sign == 1]
        neg = df[df.sign == -1]
        red_pos = pos[pos.nu <= 1.35]
        null_stats[kind] = {
            "N": int(len(pos)),
            "pos_hit30": int((pos.z_cons >= 30).sum()),
            "pos_hit30_frac": float((pos.z_cons >= 30).mean()),
            "pos_hit45": int((pos.z_cons >= 45).sum()),
            "pos_hit45_frac": float((pos.z_cons >= 45).mean()),
            "neg_hit30": int((neg.z_cons >= 30).sum()),
            "neg_hit45": int((neg.z_cons >= 45).sum()),
            "all_zmed_median": float(pos.z_med.median()),
            "all_chi_median": float(pos.chi.median()),
            "red_N_nu_le_1p35": int(len(red_pos)),
            "red_zmed_median": float(red_pos.z_med.median()),
            "red_chi_median": float(red_pos.chi.median()),
            "red_pos_hit30": int((red_pos.z_cons >= 30).sum()),
        }
    print("\n=== Null Cohort Statistics ===")
    print(pd.DataFrame(null_stats).T.round(4).to_string())
    return color_stats, null_stats


def audit_target_bias_and_sign_asymmetry():
    m = pd.read_csv(DET / "map_full.csv")
    inj = pd.read_csv(DET / "inject_target_full_base.csv.gz")
    # Merge unperturbed score z(r, j) at the evaluated grid angle j = 5*floor(pa/5)
    inj["j"] = 5.0 * np.floor(inj["angle"] / 5.0)
    merged = inj.merge(
        m[["r", "pa", "z", "first", "last"]].rename(columns={"pa": "j", "z": "z0", "first": "e0", "last": "l0"}),
        on=["r", "j"],
        how="left",
    )
    assert merged["z0"].notna().all()

    # Check bias-subtracted recovery: score_debias = score - sign*z0 (removes unperturbed residual pedestal!)
    merged["score_debias"] = merged["score"] - merged["sign"] * merged["z0"]
    merged["early_debias"] = merged["early"] - merged["sign"] * merged["e0"]
    merged["late_debias"] = merged["late"] - merged["sign"] * merged["l0"]
    merged["hit_debias"] = (merged["score_debias"] >= 30.0) & (merged["early_debias"] >= 5.0) & (merged["late_debias"] >= 5.0)
    merged["stress_debias"] = (merged["score_debias"] >= 45.0) & (merged["early_debias"] >= 5.0) & (merged["late_debias"] >= 5.0)

    # Compute 90% and 100% contours for raw(+1), raw(-1), debias(+1), strict(+1), strict_debias(+1)
    def contour(df_sub, col, thresh=0.90):
        tab = df_sub.pivot_table(index="r", columns="delta_g", values=col, aggfunc="mean")
        dm = tab.columns.to_numpy()
        v = np.min(np.where(tab.values < thresh, np.arange(len(dm))[None, :], len(dm)), axis=1) - 1
        y = np.where(v >= 0, dm[np.maximum(v, 0)], 0.0)
        return np.minimum.accumulate(pd.Series(y, index=tab.index).iloc[::-1]).iloc[::-1]

    pos = merged[merged.sign == 1]
    neg = merged[merged.sign == -1]
    ctab = pd.DataFrame({
        "null_z_med": m.groupby("r")["z"].median(),
        "null_z_max": m.groupby("r")["z"].max(),
        "pos_90": contour(pos, "hit", 0.90),
        "neg_90": contour(neg, "hit", 0.90),
        "debias_pos_90": contour(pos, "hit_debias", 0.90),
        "pos_100": contour(pos, "hit", 1.00 - 1e-9),
        "debias_pos_100": contour(pos, "hit_debias", 1.00 - 1e-9),
        "strict_pos_90": contour(pos, "stress", 0.90),
        "strict_debias_90": contour(pos, "stress_debias", 0.90),
    }).dropna(subset=["pos_90"])
    ctab.to_csv(OUT / "target_bias_and_contours.csv")
    print("\n=== Target Residual Bias & Sign/Debias/100% Contours (full_base) ===")
    print(ctab.round(2).to_string())

    # Exact recovery fractions at key inner (r, dG) points
    sub_tab = pos.groupby(["r", "delta_g"]).agg(
        raw_frac=("hit", "mean"),
        debias_frac=("hit_debias", "mean"),
        raw_strict=("stress", "mean"),
        debias_strict=("stress_debias", "mean"),
        min_score=("score", "min"),
        min_debias=("score_debias", "min"),
    ).reset_index()
    sub_tab.to_csv(OUT / "target_inner_completeness.csv", index=False)
    return ctab


def audit_outer_window_and_red_companion():
    """Test the EXISTING frozen full LSF model on the EXISTING target windows:
    1. Outer separations r = 435, 600, 700, 800, 900, 1000, 1200 mas (showing
       exact collapse of AF window sensitivity beyond 600 mas!).
    2. Realistic late-M companion colors nu_eff = 1.25 (used in full_color) vs
       1.20 (actual M5V) and 1.16 (actual M6V) at inner separations r = 30, 40, 60, 90 mas.
    """
    t0 = time.time()
    gs = params()
    d = read_img("target")
    arr = np.load(modelpath("full", True))
    data_base = setup(d, gs, arr, "full")
    s_base = primary(data_base)

    # 1. Outer separation test (r = 435..1200 mas)
    angles = np.arange(2.5, 360.0, 10.0)  # 36 angles
    outer_r = [435.0, 600.0, 700.0, 800.0, 900.0, 1000.0, 1200.0]
    outer_dm = [0.0, 2.0, 3.5, 4.0, 5.0, 6.0, 6.5]
    out_rows = []
    for rho in outer_r:
        for dm in outer_dm:
            ratio = 10.0 ** (-0.4 * dm)
            hits = 0
            hits_s = 0
            scores = []
            # Also track what fraction of target windows even have the injected companion inside [0, 17] AL
            in_win_fracs = []
            for pa in angles:
                dx, tr_ac = project(s_base["d"], s_base["z"], rho, pa)
                pos2 = s_base["c"] + dx
                # Check if companion center lands within finite samples of each window
                # 18-sample windows span [0,17], 12-sample span [3,14]
                lo = np.where(np.isfinite(s_base["d"]["image"][:, 0]), 0.0, 3.0)
                hi = np.where(np.isfinite(s_base["d"]["image"][:, 17]), 17.0, 14.0)
                in_win_fracs.append(np.mean((pos2 >= lo) & (pos2 <= hi)))

                v = inject(data_base, s_base, rho, pa, ratio, "base", None)
                j = 5.0 * math.floor(pa / 5.0)
                z, z0, z1, _ = direction(v, rho, j)
                scores.append(z)
                if z >= 30.0 and z0 >= 5.0 and z1 >= 5.0:
                    hits += 1
                if z >= 45.0 and z0 >= 5.0 and z1 >= 5.0:
                    hits_s += 1
            out_rows.append(dict(
                r=rho, delta_g=dm, n_pa=len(angles),
                mean_in_window_frac=float(np.mean(in_win_fracs)),
                min_in_window_frac=float(np.min(in_win_fracs)),
                frac_30=hits / len(angles),
                frac_45=hits_s / len(angles),
                med_score=float(np.median(scores)),
                min_score=float(np.min(scores)),
            ))
    odf = pd.DataFrame(out_rows)
    odf.to_csv(OUT / "outer_window_cutoff.csv", index=False)
    print(f"\n=== Outer AF-Window Sensitivity Cutoff (r = 435-1200 mas, elapsed {time.time()-t0:.1f}s) ===")
    print("Fraction hitting score>=30 & splits>=5 (NOTE: search map only covers r<=600 mas!):")
    print(odf.pivot(index="r", columns="delta_g", values="frac_30").round(3).to_string())
    print("\nMean / Min fraction of target windows containing companion center inside AL window:")
    print(odf.groupby("r")[["mean_in_window_frac", "min_in_window_frac"]].first().round(3).to_string())

    # 2. Companion color extrapolation test (nu_eff = 1.304, 1.25, 1.20, 1.16)
    # Check both the extrapolated LSF shape (does it go negative or oscillate?) and recovery!
    col_rows = []
    lsf_diag = []
    for cc in [1.304, 1.25, 1.20, 1.16]:
        data_c = setup(d, gs, arr, "full", cc=cc)
        h2 = data_c[7]
        prof, _ = ev(h2, s_base["c"])
        lsf_diag.append(dict(
            nu_comp=cc,
            mean_sum_prof=float(np.mean(np.sum(prof, axis=1))),
            min_pix_val=float(np.min(prof)),
            frac_windows_neg_wing=float(np.mean(np.min(prof, axis=1) < -0.005)),
            max_pix_val=float(np.max(prof)),
        ))
        rng = np.random.default_rng(20261214)
        for rho, dm in [(30.0, 2.0), (30.0, 2.5), (40.0, 2.5), (40.0, 3.0), (60.0, 3.5), (60.0, 4.0), (90.0, 4.0), (90.0, 5.0)]:
            ratio = 10.0 ** (-0.4 * dm)
            h_base, h_col = 0, 0
            for pa in angles:
                j = 5.0 * math.floor(pa / 5.0)
                # Inject with redder companion h2, keeping detector window_floor=0.012 (isolates pure LSF color effect!)
                v1 = inject(data_c, s_base, rho, pa, ratio, "base", None)
                z, z0, z1, _ = direction(v1, rho, j)
                if z >= 30.0 and z0 >= 5.0 and z1 >= 5.0:
                    h_base += 1
                # Also inject with full_color nuisance (window_floor=0.02, ac_sigma=260, shot noise)
                v2 = inject(data_c, s_base, rho, pa, ratio, "color", rng)
                z, z0, z1, _ = direction(v2, rho, j)
                if z >= 30.0 and z0 >= 5.0 and z1 >= 5.0:
                    h_col += 1
            col_rows.append(dict(nu_comp=cc, r=rho, delta_g=dm, frac_pure_lsf_color=h_base / len(angles), frac_full_color_stress=h_col / len(angles)))

    ld = pd.DataFrame(lsf_diag)
    cd = pd.DataFrame(col_rows)
    ld.to_csv(OUT / "extrapolated_lsf_diagnostics.csv", index=False)
    cd.to_csv(OUT / "companion_color_sensitivity.csv", index=False)
    print("\n=== Extrapolated Companion LSF Diagnostics (nu_eff < 1.249 is outside ALL training stars!) ===")
    print(ld.round(4).to_string(index=False))
    print("\n=== Companion Color Extrapolation Recovery Sensitivity ===")
    print(cd.pivot(index=["r", "delta_g"], columns="nu_comp", values=["frac_pure_lsf_color", "frac_full_color_stress"]).round(3).to_string())
    return odf, ld, cd


def main():
    color_stats, null_stats = audit_color_coverage_and_null()
    audit_target_bias_and_sign_asymmetry()
    audit_outer_window_and_red_companion()
    (OUT / "detector_audit_summary.json").write_text(
        json.dumps({"color_coverage": color_stats, "null_cohort": null_stats}, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
