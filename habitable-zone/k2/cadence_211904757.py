"""Conditional C5, C16 and C18 control-window and effective-weight checks.

This software reads only EPIC 211904757 products previously used in the
published workflow. No new archive calls or external confirmation tests.
"""
from collections import defaultdict
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import sys

from astropy.io import fits
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from joint import shape, CAD

ROOT = Path("findings/secondary/211904757")
OUT = ROOT / "reduction"
EVENTS = {5: [0, 1, 2], 16: [36, 37, 38], 18: [42, 43]}
FIT = pd.read_csv(ROOT / "joint/summary.csv")
E, P, D, G, DEPTH = FIT.query("model == 'posterior'").p50.to_numpy()[:5]
QUALITY = 1130799 | 2048
RESET_SHIFT = 2308.504583251346
ARCHIVES = ("FCOR", "K2SFF", "PDC")
SERIES = {
    "FCOR": "991c6a11a2c0311b232ef9f1cf06e1c3abef6a422e6872b0dee89b4249406b44",
    "K2SFF": "b481020e6f6aa6f329fc1d86c81aeb7013fdc9af881e48c75cd4708e9e61ee54",
    "PDC": "e3d4a7ccfbee717b1c009d86098f379c5fb33822e28bdc301cd8eb2833981f69",
}
CUSTOM = ("ROLL_m", "ROLL_w", "PLD_m", "PLD_w")
RANGE = .248
GUARD = .057


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def scale(a):
    a = np.asarray(a, float)
    return 1.482602218505602 * np.median(abs(a - np.median(a)))


def check(path, sha):
    if digest(path) != sha:
        raise ValueError("input digest changed: " + str(path))


def load(c):
    p = Path("archive/test/211904757_pdc16.fits" if c == 16 else f"archive/checks/211904757/mast_{c}.fits")
    q = Path(f"archive/combined/211904757/tpf_{c}.fits.gz")
    mission = pd.read_csv(ROOT / "measurements.csv")
    h = json.loads((ROOT / "c16/result.json").read_bytes())["sources"]["PDC"]["sha256"] if c == 16 else mission[(mission.source == 'PDC') & (mission.campaign == c)].sha256.item()
    check(p, h)
    r = pd.read_csv(ROOT / "camera/pixel_sources.csv").set_index("campaign").loc[c]
    check(q, r.sha256)
    with fits.open(p, memmap=False) as h:
        z = h[1].data.copy()
    with fits.open(q, memmap=False) as h:
        b = h[1].data.copy()
        ap = h[2].data.copy()
    assert np.array_equal(z["CADENCENO"], b["CADENCENO"])
    t = z["TIME"].astype(float)
    cad = z["CADENCENO"].astype(int)
    qual = z["SAP_QUALITY"].astype(int)
    ok = np.isfinite(t) & ((qual & QUALITY) == 0)
    pos = np.column_stack([b["POS_CORR1"], b["POS_CORR2"]]).astype(float)
    reset = (qual & 1572864) != 0
    impulse = (qual & 2048) != 0
    proximity = cKDTree(cad[reset, None]).query(cad[:, None])[0].astype(int)
    proximity_impulse = cKDTree(cad[impulse, None]).query(cad[:, None])[0].astype(int)
    names = {}
    alive = np.flatnonzero(np.isfinite(t))
    tree = cKDTree(t[alive, None])
    for key in ARCHIVES:
        file = ROOT / "joint" / (key + "_timeseries.csv.gz")
        check(file, SERIES[key])
        w = pd.read_csv(file)
        w = w[w.camp == c]
        dx, k = tree.query(w.bkjd.to_numpy()[:, None])
        assert max(dx) < 1.e-6 and len(np.unique(k)) == len(k)
        y = np.full_like(t, np.nan)
        y[alive[k]] = w.flux_ppm
        names[key] = y
    if c != 18:
        f = pd.read_csv(ROOT / "exofop/attachments.csv").set_index("fid").loc[440864 if c == 5 else 753656]
        file = Path("archive/records/211904757") / f["name"]
        check(file, f.sha256)
        w = pd.read_csv(file, comment="#")
        w = w[~w.fmask]
        ix = np.searchsorted(cad, w.cad)
        assert np.array_equal(cad[ix], w.cad.to_numpy())
        y = np.full_like(t, np.nan)
        y[ix] = (w.fdt_t_roll_2D / w.fdt_t_roll_2D.median() - 1.) * 1.e6
        names["K2phot"] = y
    row, col = np.indices(ap.shape)
    aperture = ((ap & 2) != 0)
    select = ((np.hypot(col - r.xpix, row - r.ypix) < 2.7) | aperture) & (ap > 0)
    pixels = b["FLUX"][:, select].astype(float)
    sums = np.column_stack([np.sum(pixels[:, aperture[select]], axis=1), pixels.sum(axis=1)])
    model_ok = ok & np.isfinite(pixels).all(axis=1) & (sums > 0).all(axis=1) & (np.abs(pos) < 3).all(axis=1)
    protected = np.array([E + i * P for i in EVENTS[c]] + ([2318.29] if c == 5 else []))
    separation = np.min(abs(t[:, None] - protected[None, :]), axis=1)
    train = model_ok & (separation > .40)
    # Position and fractional pixel regressors. Discard no points according to
    # the sign of the transit statistic, standardized flux or injected signal.
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = pixels / sums[:, 1, None]
    def scaled(x):
        return (x - np.mean(x[train], axis=0)) / np.maximum(np.std(x[train], axis=0), 1.e-9)
    frac = scaled(frac)
    rotation = np.linalg.eigh(np.cov(frac[train], rowvar=False))[1][:, -3:]
    factors = scaled(frac @ rotation)
    powers = np.column_stack([factors[:, i] * factors[:, j] for i in range(3) for j in range(i+1)])
    x, y = scaled(pos).T
    geom = np.column_stack([x, y, x*x, x*y, y*y, x**3, x*x*y, x*y*y, y**3])
    roll = scaled(geom)
    pld = np.column_stack([frac, scaled(powers), roll])
    with np.errstate(divide="ignore", invalid="ignore"):
        response = np.log(sums / np.median(sums[train], axis=0)) * 1.e6
    return dict(c=c, t=t, cad=cad, quality=qual, ok=ok, train=train,
                models={"ROLL": roll, "PLD": pld}, model_ok=model_ok, response=response,
                names=names, pos=pos, prox=proximity, flare=proximity_impulse,
                protected=protected, reset=reset, impulse=impulse,
                selected_pixels=int(select.sum()), pipeline_pixels=int(aperture.sum()))


def local_predictions(a, center, ix):
    # A blocked prediction including ALL samples inside the scoring window.
    # Fit the common detector model on up to 13 days of masked training data.
    t = a["t"] - center
    select = (abs(t) < 6.5) & (abs(t) > .36) & a["train"]
    test = a["model_ok"][ix]
    if select.sum() < 140 or test.sum() < 7:
        return {}
    ids = np.r_[np.flatnonzero(select), ix[test]]
    n = select.sum()
    dt = t[ids] / 6.5
    time = np.polynomial.legendre.legvander(dt, 3)
    Y = a["response"][select]
    out = {}
    for model, basis in a["models"].items():
        x = basis[ids]
        v = np.column_stack([time, x, dt[:, None] * x[:, -9:-7]])
        X = v[:n]
        ridge = np.diag([1.e-8] * 4 + ([.25] if model == "ROLL" else [3.]) * (v.shape[1] - 4))
        # A common robust weight for both aperture sums, with no target scoring.
        w0 = (1. - dt[:n] ** 2) ** 2
        w = w0
        for iteration in range(4):
            xw = X.T * w
            coef = np.linalg.solve(xw @ X + ridge, xw @ Y)
            r = Y - X @ coef
            sd = np.maximum(130., np.median(np.abs(r), axis=0) * 1.4826)
            w = w0 / (1. + np.mean((r / (4.5 * sd)) ** 4, axis=1))
        corrected = a["response"][ids[n:]] - v[n:] @ coef
        for j, suffix in enumerate(["_m", "_w"]):
            flux = np.full(len(ix), np.nan)
            flux[test] = corrected[:, j]
            out[model + suffix] = flux
    return out


def anchors(a, dim):
    c, t = a["c"], a["t"]
    alive = np.flatnonzero(np.isfinite(t))
    lo, hi = t[alive[[0, -1]]]
    if dim:
        for i in EVENTS[c]:
            yield "event", i, E + i * P
        return
    k = 0
    rng = np.random.default_rng(211904757 + c)
    for tc in np.arange(lo + .28, hi - .28, .56):
        center = tc + rng.uniform(-.017, .017)
        if min(abs(a["protected"] - center)) > .8:
            phase = "training" if (int((center - lo) / 4.) % 2 == 0) else "evaluation"
            yield phase, k, center
        k += 1
    for label, mask, offset in [("reset", a["reset"], OFFSETS[0]), ("impulse", a["impulse"], OFFSETS[1])]:
        for i in np.flatnonzero(mask & np.isfinite(t)):
            center = t[i] - offset
            if center - lo > RANGE and hi - center > RANGE and min(abs(a["protected"] - center)) > .80:
                yield label, int(a["cad"][i]), center


def setup():
    a = {c: load(c) for c in EVENTS}
    x = a[5]
    OFFSETS[:] = []
    for i, key in enumerate(["reset", "impulse"]):
        t = x["t"][x[key]]
        t = t[np.isfinite(t)]
        dt = t - E - P * i
        OFFSETS.append(dt[np.argmin(abs(dt))])
    return a


OFFSETS = []


@dataclass
class Window:
    campaign: int
    group: str
    idx: int
    center: float
    source: str
    cad: np.ndarray
    dt: np.ndarray
    bjd: np.ndarray
    flux: np.ndarray
    tprofile: np.ndarray
    wing: np.ndarray
    prox: np.ndarray
    pulse: np.ndarray
    X: np.ndarray
    white_residual: np.ndarray
    rejected: int


def window(a, group, idx, center, source, ix, y):
    good = np.isfinite(y) & a["ok"][ix]
    t = a["t"][ix] - center
    X = np.column_stack([np.ones(len(ix)), t / RANGE])
    outside = good & (abs(t) > GUARD)
    use = outside.copy()
    for _ in range(3):
        if min(np.sum(use & (t < 0)), np.sum(use & (t > 0))) < 4:
            return
        beta = np.linalg.lstsq(X[use], y[use], rcond=None)[0]
        dy = y - X @ beta
        sd = max(120., scale(dy[use]))
        use = outside & (abs(dy) < 5. * sd)
    keep = good & (~outside | use)
    core = shape(t[keep], D, G)
    if (core > .20).sum() < 1 or core.sum() < .70:
        return
    A = X[use]
    h = np.sum(A * (A @ np.linalg.inv(A.T @ A)), axis=1)
    white = (y[use] - A @ np.linalg.lstsq(A, y[use], rcond=None)[0]) / np.sqrt(1. - h)
    jj = ix[keep]
    return Window(a["c"], group, idx, float(center), source, a["cad"][jj], t[keep],
                  a["t"][jj], y[keep], core, use[keep], a["prox"][jj], a["flare"][jj], X[keep],
                  white, int((outside & ~use).sum()))


def extract(data, dim):
    out = []
    for c, a in data.items():
        for group, idx, center in anchors(a, dim):
            ix = np.flatnonzero(abs(a["t"] - center) < RANGE)
            if len(ix) < 9:
                continue
            values = {source: y[ix] for source, y in a["names"].items()}
            values.update(local_predictions(a, center, ix))
            for key, y in values.items():
                result = window(a, group, idx, center, key, ix, y)
                if result is not None:
                    out.append(result)
        print("windows", c, len(out), flush=True)
    return out


def group_key(w):
    return w.campaign, w.source


def collect(windows):
    out = defaultdict(list)
    for w in windows:
        out[group_key(w)].append(w)
    return out


def estimate(windows):
    # Conditional heteroscedasticity from training-window wings.
    scale_map = {}
    for key, seq in collect([w for w in windows if w.group == "training"]).items():
        residuals = np.concatenate([w.white_residual for w in seq])
        distance = np.concatenate([w.prox[w.wing] for w in seq])
        assert len(residuals) > 120 and len(residuals) == len(distance)
        nominal = scale(residuals)
        if nominal <= 5.:
            raise ValueError(key)
        for j in (0, 1, 2, 3):
            ok = np.ones(len(distance), bool) if j == 0 else (np.minimum(distance, 3) == j)
            group = scale(residuals[ok]) if ok.sum() >= 12 else nominal
            weight = ok.sum() / (ok.sum() + 80.)
            sd = np.sqrt(weight * group * group + (1.-weight) * nominal ** 2)
            scale_map[key + (j,)] = dict(n=int(ok.sum()), group_mad=group, sd=sd)
    return scale_map


def fit(w, scale_map, weighted=True, cut=0, pulse=False, adjustment=1.):
    key = group_key(w)
    sigma = np.array([scale_map[key + (min(3, d) if weighted else 0,)]["sd"] for d in w.prox]) * adjustment
    use = (w.prox > cut) & (w.pulse > (1 if pulse else 0))
    wing = w.wing & use
    if (w.tprofile[use] > .2).sum() < 1 or w.tprofile[use].sum() < .70:
        return
    if min(np.sum(wing & (w.dt < 0)), np.sum(wing & (w.dt > 0))) < 3:
        return
    # Explicit linear propagation of sideband uncertainty. For a core vector
    # y_c - X_c beta_wing, V = Sigma_c + X_c Cov(beta_wing) X_c^T.
    x = w.X[wing]
    z = w.flux[wing]
    inv = sigma[wing] ** -2
    cov = np.linalg.inv((x.T * inv) @ x)
    beta = cov @ (x.T @ (z * inv))
    rem = w.flux - w.X @ beta
    core = use & ~w.wing
    v = np.diag(sigma[core] ** 2) + w.X[core] @ cov @ w.X[core].T
    h = w.tprofile[core]
    q = np.linalg.solve(v, h)
    info = h @ q
    err = info ** -.5
    depth = -np.dot(rem[core], q) / info
    resid = rem[core] + h * depth
    chi = np.dot(resid, np.linalg.solve(v, resid))
    facts = dict(campaign=w.campaign, group=w.group, idx=w.idx, center=w.center, source=w.source,
                 weighted=weighted, skew_guard=cut, pulse_guard=pulse, ncore=int((h > .2).sum()),
                 support=h.sum() * CAD / D, rejected=w.rejected, depth=depth, err=err, z=depth/err,
                 shape_chi2=chi, shape_dof=int(core.sum()-1), b0=cov[0,0], b1=cov[0,1], b2=cov[1,1])
    return facts, use, sigma, rem


def score_controls(windows, sigmas):
    rows = []
    for w in windows:
        for weighted in (False, True):
            out = fit(w, sigmas, weighted)
            if out is None:
                continue
            row, use, sd, rem = out
            rows.append(row)
    frame = pd.DataFrame(rows)
    # Inflate errors for any residual calibration shortfall. Separate controls
    # will evaluate the trained factors. Do not reduce them below unity.
    inflation = {}
    for (c, source, weighted), values in frame[frame.group == "training"].groupby(["campaign", "source", "weighted"]):
        inflation[(int(c), source, bool(weighted))] = max(1., scale(values.z), np.quantile(abs(values.z), .682689))
    frame["factor"] = [inflation[(r.campaign, r.source, r.weighted)] for r in frame.itertuples()]
    frame["error_cal"] = frame.err * frame.factor
    frame["z_cal"] = frame.depth / frame.error_cal
    # Because no clipping or fitting uses the protected samples, injecting a
    # template translated by exactly +/-1,000 ppm changes the recovered depth
    # linearly. Explicitly check this identity on a subset from every group.
    from dataclasses import replace
    for group in collect([w for w in windows if w.group == "evaluation"]).values():
        for w in group[:4]:
            for sign in (-1, 1):
                facts = fit(w, sigmas)[0]
                test = replace(w, flux=w.flux - sign * 1000. * w.tprofile)
                recovered = fit(test, sigmas)[0]["depth"] - facts["depth"]
                if abs(recovered - sign * 1000.) > 1.e-4:
                    raise ValueError("failed linear transfer")
    return frame, inflation


def stats(d):
    z = d.z_cal.to_numpy()
    y = d.depth.to_numpy()
    err = d.error_cal.to_numpy()
    return pd.Series(dict(n=len(d), median_depth=np.median(y), mad_depth=scale(y),
                          q68=np.quantile(abs(y), .682689), q95=np.quantile(abs(y), .95),
                          median_error=np.median(err), robust_z=scale(z),
                          q95_z=np.quantile(abs(z), .95), low3=int((z < -3.).sum()),
                          high3=int((z > 3.).sum()), injected_dim3=int((((y+1000.)/err) >= 3.).sum()),
                          injected_bright3=int((((1000.-y)/err) >= 3.).sum()),
                          median_support=np.median(d.support)))


def brief_controls(df):
    rows = []
    for cols in (["source", "group", "weighted"], ["campaign", "source", "group", "weighted"]):
        for k, d in df.groupby(cols):
            row = dict(zip(cols, k))
            if "campaign" not in row:
                row["campaign"] = 0
            rows.append({**row, **stats(d).to_dict()})
    return pd.DataFrame(rows)


def outpath(name):
    return OUT / name


def compressed(df, file):
    import gzip
    file.write_bytes(gzip.compress(df.to_csv(index=False, float_format="%.10g", lineterminator="\n").encode(),
                                   compresslevel=6, mtime=0))


def survey():
    data = setup()
    controls = extract(data, False)
    sigmas = estimate(controls)
    results, inflation = score_controls(controls, sigmas)
    summary = brief_controls(results)
    summary.to_csv(outpath("window_performance.csv"), index=False)
    compressed(results, outpath("window_controls.csv.gz"))
    params = [dict(campaign=c, source=s, group=d, **value,
                   inflation_equal=inflation[c,s,False], inflation_graded=inflation[c,s,True])
              for (c,s,d), value in sigmas.items()]
    pd.DataFrame(params).to_csv(outpath("noise_model.csv"), index=False)
    print(summary.query("group == 'evaluation' and campaign == 0")[
        ["source","weighted","n","mad_depth","q68","q95","median_error","robust_z","low3","high3",
         "injected_dim3","injected_bright3"]].round(2).to_string(index=False), flush=True)
    return data, results, sigmas, inflation


if __name__ == "__main__":
    survey()
