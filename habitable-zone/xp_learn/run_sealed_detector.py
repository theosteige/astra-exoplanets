"""Turnkey reproducible CLI to apply the sealed Gaia DR4 XP companion detector.

Usage example (for subsequent sealing and audit/target execution by caller):
  source env.sh
  python3 xp_learn/run_sealed_detector.py \
      --xp-glob "/path/to/XpEpochSpectrum/*.parquet" \
      --im-glob "/path/to/EpochImage/*.parquet" \
      --meta-csv "/path/to/sources_meta.csv" \
      --out-dir "/path/to/out_dir" \
      [--trajectories-csv "/path/to/tracks.csv"] \
      [--modes shape anchored] \
      [--bands rp bp]

Strictly verifies `xp_learn/outputs/frozen_model.sha256` before reading ANY input data.
`meta-csv` must contain columns: `source_id`, `bp_rp`, `phot_g_mean_mag`.
Optional `trajectories-csv` must contain columns:
  `source_id`, `track`, `t_obs` (or `transit_id`), `rho_mas`, `pa_deg`.
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import xp_detector as xd


def verify_seal(lock_path: Path) -> Path:
    assert lock_path.is_file(), f"Missing seal file: {lock_path}"
    for line in lock_path.read_text().splitlines():
        digest, rel = line.split(maxsplit=1)
        p = HERE / rel
        assert p.is_file(), f"Missing sealed artifact: {p}"
        actual = xd.sha256_file(p)
        assert actual == digest, f"Seal SHA-256 mismatch on {rel}: {actual} != {digest}"
    return HERE / "outputs/frozen_xp_model.npz"


def read_parquets(pattern: str, cols: list[str], source_ids: set[int]) -> pd.DataFrame:
    paths = sorted(glob.glob(pattern))
    assert paths, f"No parquet files matched: {pattern}"
    parts = []
    for p in paths:
        pf = pq.ParquetFile(p)
        use_cols = [c for c in cols if c in pf.schema_arrow.names]
        df = pf.read(columns=use_cols, use_threads=False).to_pandas()
        df = df[df["source_id"].isin(source_ids)]
        if len(df):
            parts.append(df)
    assert parts, f"No matching source_ids found in {pattern}"
    return pd.concat(parts, ignore_index=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="Run sealed Gaia DR4 XP companion detector.")
    ap.add_argument("--xp-glob", required=True, help="Glob for XpEpochSpectrum parquet files")
    ap.add_argument("--im-glob", required=True, help="Glob for EpochImage parquet files")
    ap.add_argument("--meta-csv", required=True, help="CSV with source_id, bp_rp, phot_g_mean_mag")
    ap.add_argument("--out-dir", required=True, help="Directory to write detector outputs")
    ap.add_argument("--lock-file", default=str(HERE / "outputs/frozen_model.sha256"), help="Frozen SHA-256 lock file")
    ap.add_argument("--trajectories-csv", default=None, help="Optional CSV of orbital tracks (source_id, track, t_obs, rho_mas, pa_deg)")
    ap.add_argument("--modes", nargs="+", default=["shape", "anchored"], choices=["shape", "anchored"])
    ap.add_argument("--bands", nargs="+", default=["rp", "bp"], choices=["rp", "bp"])
    args = ap.parse_args()

    model_path = verify_seal(Path(args.lock_file))
    meta_df = pd.read_csv(args.meta_csv).set_index("source_id")
    assert {"bp_rp", "phot_g_mean_mag"} <= set(meta_df.columns), "meta_csv must include bp_rp and phot_g_mean_mag"
    sids = set(map(int, meta_df.index.tolist()))

    xp_cols = [
        "source_id", "transit_id", "bp_obs_time", "rp_obs_time",
        "bp_pseudo_wavelength", "bp_flux", "bp_flux_error", "bp_masked_samples",
        "rp_pseudo_wavelength", "rp_flux", "rp_flux_error", "rp_masked_samples",
        "bp_gate", "rp_gate", "window_class",
        "bp_ccd_info_flags", "bp_ccd_proc_flags", "rp_ccd_info_flags", "rp_ccd_proc_flags",
        "bp_ac_window_centre", "bp_ac_ce", "bp_ac_rate",
        "rp_ac_window_centre", "rp_ac_ce", "rp_ac_rate",
    ]
    im_cols = ["source_id", "transit_id", "ccd_row", "g_class", "scan_pos_angle", "sample_size_al"]

    xp_df = read_parquets(args.xp_glob, xp_cols, sids)
    im_df = read_parquets(args.im_glob, im_cols, sids)

    trajectories = None
    if args.trajectories_csv:
        tdf = pd.read_csv(args.trajectories_csv)
        trajectories = {}
        for (sid, tr_name), g in tdf.groupby(["source_id", "track"]):
            g = g.sort_values("t_obs")
            t_ref = g["t_obs"].to_numpy(dtype=np.float64)
            r_ref = g["rho_mas"].to_numpy(dtype=np.float64)
            # Unwrap PA in radians for clean interpolation across 0/360 deg
            pa_unw = np.rad2deg(np.unwrap(np.deg2rad(g["pa_deg"].to_numpy(dtype=np.float64))))
            trajectories.setdefault(int(sid), []).append(
                dict(
                    name=str(tr_name),
                    rho_fn=lambda t, tr=t_ref, rr=r_ref: np.interp(t, tr, rr),
                    pa_fn=lambda t, tr=t_ref, pr=pa_unw: np.interp(t, tr, pr) % 360.0,
                )
            )

    res = xd.apply_frozen_detector(
        model_path=model_path,
        xp_df=xp_df,
        im_df=im_df,
        meta_df=meta_df,
        modes=args.modes,
        bands=args.bands,
        trajectories=trajectories,
    )

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = dict(
        model_sha256=res["model_sha256"],
        detector_py_sha256=xd.sha256_file(HERE / "xp_detector.py"),
        n_input_sources=len(meta_df),
        thresholds=res["thresholds"],
        outputs={},
    )
    for key, df in res["maps"].items():
        p = out_dir / f"xp_maps_{key}.csv"
        df.to_csv(p, index=False, float_format="%.6g")
        manifest["outputs"][f"maps_{key}"] = dict(file=p.name, rows=len(df), sha256=xd.sha256_file(p))
    for key, df in res["paths"].items():
        p = out_dir / f"xp_paths_{key}.csv"
        df.to_csv(p, index=False, float_format="%.6g")
        manifest["outputs"][f"paths_{key}"] = dict(file=p.name, rows=len(df), sha256=xd.sha256_file(p))

    mpath = out_dir / "xp_run_manifest.json"
    mpath.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Sealed XP detector run complete: {mpath}")


if __name__ == "__main__":
    main()
