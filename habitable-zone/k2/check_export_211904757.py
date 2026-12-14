"""Reconstruct all FCOR depths by full linear regression and correlated GLS."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from export_211904757 import freeze, OUT, digest


def check_table(folder, tagged):
    raw = pd.read_csv(folder/"FCOR_cadences.csv")
    cov = pd.read_csv(folder/"FCOR_covariance.csv")
    summaries = pd.read_csv(folder/("fixed_depths.csv" if tagged else "event_depths.csv"))
    summaries = summaries[(summaries.source=="FCOR") & (summaries["mode"]=="primary")]
    results = []
    for cycle,rows in raw.groupby("cycle"):
        core = rows[rows.wing==0].sort_values("cadence")
        expected = summaries[summaries["cycle" if tagged else "idx"]==cycle].iloc[0]
        for mode in ("", "stress_") if tagged else ("",):
            err = rows[mode+"error_ppm"].to_numpy()
            x = np.column_stack([np.ones(len(rows)), rows.xline, -rows["shape"]])
            factor = np.linalg.inv((x.T/err**2)@x)
            solution = factor@((x.T/err**2)@rows.raw_ppm)
            m = cov[cov.cycle==cycle].pivot(index="cadence_i",columns="cadence_j",values=mode+"cov_ppm2")
            assert np.array_equal(m.index.to_numpy(),core.cadence.to_numpy())
            assert np.array_equal(m.columns.to_numpy(),core.cadence.to_numpy())
            np.linalg.cholesky(m)
            w = np.linalg.solve(m.to_numpy(),core["shape"])
            den = w@core["shape"]
            d = -(w@core.residual_ppm)/den
            assert abs(d - solution[2])<1.e-5 and abs(d-expected.depth)<1.e-5
            assert abs(den**-.5-factor[2,2]**.5)<1.e-5 and abs(den**-.5-expected[mode+"err"])<1.e-5
            results.append(dict(cycle=int(cycle),mode=mode or "base",n=len(rows),core=len(core),
                                depth=float(d),error=float(den**-.5)))
    return results


if __name__=="__main__":
    freeze()
    for folder,tagged in ((OUT,False),(OUT.parent/"old_dip/three",True)):
        stats=check_table(folder,tagged)
        print(folder, "verified", len(stats), "full and correlated fits")
