"""Exploratory covariance mixtures of control depths. No target application."""
import numpy as np
import pandas as pd
from export_211904757 import freeze, OUT


def main():
    freeze()
    x = pd.read_csv(OUT / "window_controls.csv.gz")
    pool = x[(~x.weighted) & x.group.isin(["training", "evaluation"])]
    result = []
    for names in (["FCOR", "K2SFF"], ["FCOR", "K2SFF", "PDC", "PLD_w", "PLD_m", "ROLL_w", "ROLL_m"]):
        rows = pool.pivot(index=["campaign", "group", "idx"], columns="source", values="depth")[names].dropna()
        calibration = rows.xs("training", level=1)
        scales = np.median(abs(calibration), axis=0) * 1.4826
        cov = np.cov(np.clip(calibration, -3*scales, 3*scales).T)
        weights = np.linalg.solve(cov + np.diag(.05 * scales ** 2), np.ones(len(names)))
        weights /= weights.sum()
        for group in ("training", "evaluation"):
            vals = rows.xs(group, level=1)
            for key, values in [("FCOR", vals.FCOR), ("mixture", vals @ weights)]:
                result.append(dict(method=key, group=group, sources=len(names), n=len(vals),
                                   median=np.median(values), mean=np.mean(values),
                                   mad=1.4826 * np.median(abs(values - np.median(values))),
                                   q95=np.quantile(abs(values), .95),
                                   **{f"weight_{k}": v if key=="mixture" else float(k=="FCOR")
                                      for k,v in zip(names, weights)}))
    pd.DataFrame(result).to_csv(OUT / "mixture_controls.csv", index=False)


if __name__ == "__main__":
    main()
