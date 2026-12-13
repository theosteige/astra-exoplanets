#!/usr/bin/env python3
"""Portable audit of the transit and radial-velocity evidence for HIP 8152.

The default audit is offline, needs only NumPy + SciPy, and never imports the
discovery pipeline. --scan additionally needs a C++17 compiler to replay the
full blind period selection. --refetch needs Astropy and Internet access.
See README.md for assumptions and for the distinction between the audit
and the full posterior analysis in the paper.
"""
from pathlib import Path
import argparse, csv, ctypes, hashlib, io, json, os, subprocess, tempfile
from functools import lru_cache

for _var in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS",
             "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"
import numpy as np
from scipy.linalg import cholesky, solve_triangular, cho_solve
from scipy.ndimage import uniform_filter1d
from scipy.optimize import least_squares, minimize, brentq
from scipy.special import ndtr, ndtri, log_ndtr, logsumexp, softmax
from scipy.stats import qmc

BASE = Path(__file__).resolve().parent
OBS = BASE / "measurements"
TABLES = BASE / "tables"
META = json.loads((OBS / "sources.json").read_text())
DAY = 86400.0
TAU = .0756 * .958 / .838**(1/3)
# Box solution as saved in the initial discovery. Used only to locate windows.
PEAK = (40.75389187000777, 1423.1456418018497, .2642924245785199)
SECTORS = [3, 30, 97, 107, 108]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records(path):
    with path.open(newline="", encoding="utf-8") as src:
        return list(csv.DictReader(src))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def hashes():
    manifest = BASE / "SHA256SUMS"
    if manifest.exists():
        items = manifest.read_text().splitlines()
        for row in items:
            ref, path = row.split("  ", 1)
            p = (BASE / path).resolve()
            require(BASE in p.parents and digest(p.read_bytes()) == ref, "Integrity error in " + path)
        print("Verified", len(items), "files against SHA256SUMS")
    for h in META:
        path = OBS / h["bundle_file"]
        require(digest(path.read_bytes()) == h["bundle_sha256"], "Changed data in " + str(path))
    print("Six photometry files verified")


@lru_cache(None)
def raw(sec, cadence=120):
    name = f"s{sec:03d}_{cadence:03d}s.npz"
    h = next(q for q in META if q["bundle_file"] == name)
    require(h["TICID"] == 164767175 and h["SECTOR"] == sec and h["TIMESYS"] == "TDB"
            and h["BJDREFI"] == 2457000 and h["BJDREFF"] == 0, name)
    with np.load(OBS / name, allow_pickle=False) as q:
        cols = {k: q[k] for k in q.files}
    require(all(len(v) == h["nrows"] for v in cols.values()), "Inconsistent row counts")
    return cols


def refetch():
    from astropy.io import fits
    from urllib.request import urlopen
    from urllib.parse import urlparse
    for h in META:
        url = h["archive_url"]
        require(urlparse(url).scheme == "https" and urlparse(url).hostname in
                {"stpubdata.s3.amazonaws.com", "mast.stsci.edu", "archive.stsci.edu"}, url)
        with urlopen(url, timeout=120) as answer:
            buf = answer.read(h["nbyte"] + 1)
        require(digest(buf) == h["archive_sha256"], "Upstream file changed. Check version of " + url)
        with fits.open(io.BytesIO(buf), memmap=False) as hdus:
            require(hdus[0].header["TICID"] == 164767175, "Wrong target")
            for k, a in raw(h["SECTOR"], round(h["TIMEDEL"]*DAY)).items():
                require(np.array_equal(hdus[1].data[k], a, equal_nan=True), "Column mismatch " + k)
        print(h["file"], "matches archive SHA-256 and all eight extracted columns", flush=True)


def mad(x):
    return 1.4826022 * np.median(abs(x - np.median(x)))


def offset(t, period, epoch):
    return t - epoch - period*np.rint((t - epoch)/period)


def bins(sec):
    """Derive discovery bins from native data. No input ephemeris of P40."""
    a = raw(sec)
    t, f = a["TIME"].astype(float), a["PDCSAP_FLUX"].astype(float)
    ok = (a["QUALITY"] == 0) & np.isfinite(f + t) & (f > 0)
    block = np.zeros(len(t), bool)
    for entry in records(OBS / "known.csv"):
        p, e, h = (float(entry[k]) for k in ("pl_orbper", "t0", "pl_trandur"))
        block |= abs(offset(t, p, e)) < 1.65 * .5 * min(.21*p, h/24.)
    allowed = ok & ~block
    norm = np.where(ok, f/np.median(f[allowed]) - 1., 0.)
    err = np.clip(mad(np.diff(norm)[ok[1:] & ok[:-1]]) / np.sqrt(2.), 8e-6, .25)
    n = max(3, round(float(np.clip(15*TAU, .62, 1.50))*.55*720)) | 1

    def filt(x):
        a = uniform_filter1d(x, n, mode="constant")
        return uniform_filter1d(a, n, mode="constant")

    weights = allowed.astype(float)
    for j in range(4):
        den = filt(weights)
        model = filt(weights*norm)/np.maximum(den, 1e-8)
        if j < 3:
            r = norm - model
            s = max(err, mad(r[ok & (den > .3)]))
            weights = allowed*(1. - np.clip(r/(4.75*s), -1, 1)**2)**2
    use = (den > .235) & np.isfinite(model)
    baseline = np.interp(np.arange(len(t)), np.flatnonzero(use), model[use])
    y = (norm - baseline)/(1. + baseline)
    keep = allowed & (abs(model) <= .45) & (abs(y) < .5)
    keep &= uniform_filter1d(ok.astype(float), 125, mode="constant") > .48
    keep &= ~((abs(y) > 7*err) & (abs(np.roll(y, 1)) < 3.4*err)
              & (abs(np.roll(y, -1)) < 3.4*err))
    group = np.flatnonzero(keep)//6
    count = np.bincount(group)
    pick = count >= 3
    def mean(x):
        return np.bincount(group, weights=x[keep])[pick] / count[pick]
    b, flux = mean(t), mean(y)
    sig = mad(flux)
    pick2 = abs(flux) < max(.3, 25*sig)
    z = np.clip(flux[pick2], -9*sig, 9*sig)
    w = count[pick][pick2] / (6*sig**2)
    return b[pick2], z - np.average(z, weights=w), w


def search(t, flux, w):
    """Replay the discovery search, including the inverted control."""
    x = np.ascontiguousarray(t - t.min(), dtype="f8")
    freq = np.arange(42**(-1/3), .47**(-1/3), TAU*.30/(3*x.max()), dtype="f8")**3
    phase = np.minimum(.14, TAU*freq**(2/3))
    n = np.clip(np.rint(5/phase), 24, 16000).astype("i4")
    d = np.maximum(1, np.rint((phase*n)[:, None]*np.array([.5, .74, .96, 1.26]))).astype("i4")
    wt = np.ascontiguousarray(w, dtype="f4")
    wy = np.ascontiguousarray(-flux*wt, dtype="f4")
    out = np.zeros(((len(freq)+95)//96, 2, 6), dtype="f8")
    c = ctypes
    p, i, r = c.c_void_p, c.c_int, c.c_double
    print("Scanning", len(freq), "frequencies and four widths, both signs", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        lib = str(Path(tmp) / "box_search.so")
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-ffast-math", "-O3",
                        "-fPIC", "-shared", str(BASE/"bls.cpp"), "-o", lib], check=True)
        fold = c.CDLL(lib).fold
        fold.argtypes = [p, p, p, i, p, p, p, i, i, r, r, i, p]
        fold.restype = i
        rc = fold(x.ctypes.data, wt.ctypes.data, wy.ctypes.data, len(x), freq.ctypes.data,
                  n.ctypes.data, d.ctypes.data, len(freq), 4, wt.sum(dtype="f8"),
                  wy.sum(dtype="f8"), 96, out.ctypes.data)
        require(rc == 0, "Box scan failed")
    fits = []
    for j, tag in enumerate(("dimming", "brightening")):
        top = out[np.argmax(out[:, j, 0]), j]
        m = int(top[1])
        period = 1./freq[m]
        epoch = t.min() + ((top[2]+.5*top[3])/n[m] % 1)*period
        duration = top[3]/n[m]*period
        print(f"{tag} peak {period:.9f} d, epoch {epoch:.7f}, width {duration*24:.3f} h,"
              f" score {np.sqrt(top[0]):.4f}")
        fits.append((period, epoch, duration))
    require(abs(fits[0][0] - PEAK[0]) < .003, "Unexpected discovery peak")
    return fits[0]


def discovery(repeat):
    data = [bins(sec) for sec in SECTORS]
    t, f, w = (np.concatenate(col) for col in zip(*data))
    require(len(t) == 13480, "Unexpected number of search bins")
    print(len(t), "search bins in 5 sectors")
    p, t0, d = search(t, f, w) if repeat else PEAK
    if not repeat:
        print("Using archived search maximum. Add --scan for blind period selection.")
    sum_w, sum_y = [], []
    for sec, (t, f, w) in zip(SECTORS, data):
        m = abs(offset(t, p, t0)) <= .5*d
        if m.any():
            sum_w.append(w[m].sum())
            sum_y.append(-np.dot(f[m], w[m]))
            print(f"S{sec}  {m.sum():2d} in-box bins  mean loss {sum_y[-1]/sum_w[-1]*1e6:6.1f} ppm")
    a, b = np.array(sum_y), np.array(sum_w)
    k = int(np.argmax(2*a - b*a.sum()/b.sum()))
    score = sum(a)/np.sqrt(sum(b))
    rem = (sum(a) - a[k])/np.sqrt(sum(b) - b[k])
    print(f"Recentered box statistic {score:.4f}, dropping strongest sector {rem:.4f}")
    require(len(a) == 3 and abs(score-11.8063) < .04 and abs(rem-9.404) < .04,
            "Failed event check")
    return p, t0 + round((4276. - t0)/p)*p


# Independent, exposure-integrated, quadratic-limb-darkening calculation.
# Integrate stellar rings intercepted by the dark disk. The fit need not call
# batman, emcee, celerite or any astronomy package. Half-overlap ring limits
# isolate the contact discontinuities. All fluxes below are ppm.
NODES, WTS = np.polynomial.legendre.leggauss(36)


def loss(dt, p, k, impact, duration, u=.319, v=.265, exposure=120.):
    dt = np.asarray(dt, float)
    m = abs(dt) <= duration*.5 + exposure/(2*DAY)
    result = np.zeros(len(dt))
    if not m.any():
        return result
    within = dt[m, None] + (np.arange(5)-2) * (exposure/5/DAY)
    chord = ((1. + k)**2 - impact**2) / np.sin(np.pi*duration/p)**2
    z = np.sqrt(impact**2 + chord*np.sin(2*np.pi*within.ravel()/p)**2)[:, None]
    rmax = np.minimum(1., z + k)
    rmin = np.minimum(1., abs(z - k))
    r = .5 * (rmax + rmin + (rmax-rmin)*NODES)
    cosine = (r*r + z*z - k*k)/np.maximum(2*r*z, 1.e-30)
    phi = np.arccos(np.clip(cosine, -1., 1.))
    mu = np.sqrt(np.maximum(0., 1.-r*r))
    partial = (rmax-rmin).ravel() * ((phi*r*(1.-u*(1.-mu)-v*(1.-mu)**2)) @ WTS)
    # Rings fully inside the occulter at small center separation.
    z2 = np.maximum(0., k-z.ravel())**2
    full = np.pi*((1-u-v)*z2 + (u+2*v)*(2./3.)*(1.-(1.-z2)**1.5)
                  - v*(z2-.5*z2**2))
    result[m] = 1e6*((full+partial)/(np.pi*(1-u/3-v/6))).reshape(-1,5).mean(axis=1)
    return result


# These approximate masks apply only in the post-detection physical fit.
OTHER = [(1393.0855, 10.7511248, .143), (1398.2869, 19.60530, .196),
         (1387.2577, 5.839278, .129)]
CLOCK = [(30, -53), (97, -8), (107, 0), (108, 1)]
SCALES = {30: -.02050064, 97: .03039219, 107: .00032127, 108: .09065165}


def window(sec, c, p0, e0):
    """Recover native q=0 PDCSAP windows from the original row arrays."""
    h = raw(sec, 20 if sec == 97 else 120)
    t = h["TIME"].astype(float)
    tmid = e0 + p0*c
    f, err = [h[name].astype(float) for name in ("PDCSAP_FLUX", "PDCSAP_FLUX_ERR")]
    use = (h["QUALITY"] == 0) & np.isfinite(t + f + err) & (abs(t-tmid) < .62)
    use &= (f > 0) & (err > 0)
    for epoch, period, dur in OTHER:
        use &= abs(offset(t, period, epoch)) >= .81*dur
    if sec == 97:
        # This event was absent in the initially searched series.
        slow = raw(97)
        hit = abs(slow["TIME"]-tmid) < .12
        nclean = (hit & (slow["QUALITY"] == 0) & np.isfinite(slow["PDCSAP_FLUX"])).sum()
        require(nclean == 0, "Unexpected use of S97 by original search")
    idx = np.flatnonzero(use)
    group = np.r_[0, np.cumsum(np.diff(t[idx]) > .25)]
    idx = idx[np.isin(group, group[abs(t[idx]-tmid) < .14])]
    t, f, err = t[idx], f[idx], err[idx]
    if sec == 97:
        cad = h["CADENCENO"][idx].astype("i8")
        ix = (cad - cad[0])//6
        n = np.bincount(ix)
        keep = n >= 3
        def total(a):
            return np.bincount(ix, weights=a)[keep]
        t, f, err = total(t)/n[keep], total(f)/n[keep], np.sqrt(total(err**2))/n[keep]
    baseline = np.median(f[abs(t-tmid) > (.16 if sec == 97 else .6*.26429)])
    y, s = (f/baseline-1.)*1e6, err/baseline*1e6
    X = np.column_stack([np.ones(len(t)), t-tmid])
    resid = y-X@np.linalg.lstsq(X,y,rcond=None)[0]
    noise = mad(np.diff(y))/np.sqrt(2.)
    if sec != 97:
        noise = max(noise, .85*np.median(s))
    ok = abs(resid) < max(7*noise, 3500. if sec == 97 else 2500.)
    return t[ok], y[ok], s[ok], X[ok]


def photometry(p0, e0):
    segments = [(sec, cy, *window(sec, cy, p0, e0)) for sec, cy in CLOCK]
    # Check the exact set of selected observations against the figure table,
    # without using its fluxes, baseline or model as input data.
    saved = records(TABLES/"lightcurve.csv")
    for sec, cy, t, y, s, X in segments:
        rows = [a for a in saved if int(a["sec"]) == sec]
        require(len(rows) == len(y) and max(abs(np.array([float(v["btjd"]) for v in rows])-t)) < 1.e-7,
                f"Unexpected observations in sector {sec}")
    print(sum(len(seg[2]) for seg in segments), "distinct selected samples, all unflagged")
    # Independently fit three discovery windows. Uncorrelated errors only,
    # analogous to the initial timing fit, before using any S97 fluxes.
    def fit(segs, u, v):
        scale = np.r_[.01, .0001, .003, .2, .02]
        def objective(x):
            e, p, k, b, d = x
            vals = []
            for sec, cy, t, y, s, X in segs:
                drop = loss(t - (e+cy*p), p, k, b, d, u, v)
                A = X/s[:, None]
                r = (y+drop)/s
                vals.append(r - A@np.linalg.lstsq(A, r, rcond=None)[0])
            return np.concatenate(vals)
        bounds = ([e0-.06,p0-.002,.01,.00001,.14], [e0+.06,p0+.002,.06,.97,.40])
        sol = min([least_squares(objective,[e0,p0,.026,b,.255],bounds=bounds,
                              x_scale=scale, max_nfev=125, ftol=1e-10)
                   for b in (.18,.57,.83)], key=lambda opt: opt.cost)
        return sol.x

    first = fit([v for v in segments if v[0] != 97], .36, .23)
    e, p, k, b, d = first
    print(f"Three-window fit  P={p:.8f} d, reference={e:.6f}, duration={d*24:.3f} h")
    print(f"Predicted S97 midpoint {e-8*p:.6f} BTJD")
    sec, cy, t, y, s, X = segments[1]
    g = loss(t - (e+cy*p), p, k, b, d, .36, .23)
    A = np.column_stack([X, -g/g.max()])/s[:,None]
    c1 = np.linalg.inv(A.T@A)
    estimate = c1 @ (A.T@(y/s))
    print(f"  S97 only, frozen shape  {estimate[-1]:.1f} ± {np.sqrt(c1[-1,-1]):.1f} ppm"
          "  (white-noise approximation)")
    require(estimate[-1] > 0 and abs(p - 40.7536)<.0007, "Failure to recover S97")

    joint = fit(segments, .319, .265)
    e, p, k, b, d = joint
    dep = loss([0.], p, k, b, d)[0]
    print(f"Four-window point fit  P={p:.8f} d, reference={e:.6f}, duration={d*24:.3f} h,"
          f" k={k:.5f}, center={dep:.0f} ppm")
    require(abs(p-40.7533944)<.0005 and 675<dep<930, "Unexpected four-window solution")

    # Audit the plotted single-event estimates by dense covariance algebra.
    # Inputs here are explicitly conditional on the reference posterior.
    pairs = list(csv.reader((TABLES/"shape.csv").open()))[1:]
    shape = {q:float(x) for q,x in pairs}
    args = [shape[z] for z in ["p","k","impact","dur","u","v"]]
    p, k, b, d, u, v = args
    catalog = {int(row["sec"]):row for row in records(TABLES/"passages.csv")}
    print("Fixed-geometry estimates with dense Matérn-3/2 covariance")
    for sec, cy, t, y, s, X in segments:
        mid = float(catalog[sec]["btjd"])
        template = loss(t-mid, *args)/loss([0.], *args)[0]
        r = np.sqrt(3.)*abs(t[:,None]-t)*24/1.5971920
        cov = 55.811318**2 * (1.+r)*np.exp(-r)
        cov[np.diag_indices(len(t))] += (s*np.exp(SCALES[sec]))**2
        L = cholesky(cov, lower=True)
        q = solve_triangular(L,np.column_stack([X,-template,y]),lower=True)
        G = q.T@q
        B = np.linalg.inv(G[:-1,:-1])
        beta = B@G[:-1,-1]
        sigma = np.sqrt(B[-1,-1])
        print(f"  S{sec:<3d} n={len(t):3d}   {beta[-1]:6.1f} ± {sigma:5.1f} ppm")
        require(abs(beta[-1]-float(catalog[sec]["depth"])) < 1.5 and
                abs(sigma-float(catalog[sec]["e_depth"])) < .5, "Inconsistent event fit")
    return joint


# Fixed inferior conjunctions used at the time of the first external prediction.
FROZEN = [(10.7511248, 3973.354682), (19.6050966, 3986.17995),
          (40.75389187, 4275.91807), (5.83932, 3985.743)]
# Subsequent solution used in the velocity analysis. The orbit is never retuned on the RVs.
ADOPTED = [(10.751143, 1393.080052), (19.60517, 1398.300838),
           (40.753401, 4275.915580), (5.839278, 1387.2577)]


def rv_basis(t, frame=ADOPTED):
    return np.column_stack([-np.sin((2*np.pi/p)*(t-e)) for p,e in frame])


def velocities():
    def array(name, cols):
        return np.array([[float(r[c]) for c in cols] for r in records(OBS/name)
                         if all(r[c] for c in cols)])
    # Assemble the velocities from independent source selections. Do not count
    # the duplicate Keck publication as extra measurements.
    names = ("BJD","RVel","e_RVel")
    early = array("tks16_selection.csv", names)
    late = array("tks20_selection.csv", names)
    vlt = array("dace_selection.csv", ("rjd","rv","rv_err"))
    early, late = (v[v[:,0].argsort()] for v in (early, late))
    require(len(early)==len(late)==94 and len(vlt)==26, "Unexpected velocity counts")
    require(np.all(abs(early-late) < np.array([.00001,.0051,.0051])), "Keck tables disagree")
    late[:,0] -= 2457000.
    vlt[:,0] -= 57000.
    a = np.vstack([np.column_stack([np.full(len(m),i),m]) for i,m in enumerate([late,vlt])])
    inst, t, y, sig = a[a[:,1].argsort()].T
    inst = inst.astype(int)
    checked = array("rv.csv", ("I","t","rv","err","y"))
    require(np.allclose(np.column_stack([inst,t,y,sig]), checked[:,:4], rtol=0,atol=2e-8),
            "Velocity assembly differs")
    require(np.all(np.diff(t)>0) and (sig>0).all(), "Invalid dates or errors")
    for z in np.unique(inst):
        y[inst==z] -= np.median(y[inst==z])
    require(np.allclose(y,checked[:,4],rtol=0,atol=2e-8), "Zero points differ")
    print("Keck publications agree for the same 94 velocities. VLT adds 26 epochs.")

    # Honest failed prediction. Only the instrument intercept may change.
    m = inst==1
    W = rv_basis(t[m], FROZEN)
    res = y[m] - W[:,:2] @ [2.631, 2.542]
    rms0, rms1 = res.std(), (res - 2.295*W[:,2]).std()
    print(f"VLT held out, frozen Keck model   b+c RMS {rms0:.4f} m/s,"
          f" adding full P40 RMS {rms1:.4f} m/s  (worse)")
    require(abs(rms0-1.515)<.002 and abs(rms1-1.756)<.002, "Held-out result changed")

    # Profile the additive white jitter(s) in separate and combined fits.
    waves = rv_basis(t)
    for label, use, expected in (("Keck",inst==0,2.29), ("VLT",inst==1,.814),
                                  ("Combined",inst>=0,1.529)):
        loc = inst[use]-inst[use].min()
        off = np.eye(loc.max()+1)[loc]
        M = np.column_stack([off,waves[use,:3]])
        def nll(logj, report=False):
            var = sig[use]**2 + np.exp(2.*logj[loc])
            x = M / np.sqrt(var[:,None])
            b = y[use] / np.sqrt(var)
            beta = np.linalg.lstsq(x,b,rcond=None)[0]
            if report:
                return beta[-1],np.sqrt(np.linalg.inv(x.T@x)[-1,-1])
            return .5*(np.dot(b-x@beta,b-x@beta) + np.log(var).sum())
        ans = minimize(nll,np.zeros(off.shape[1]),method="Nelder-Mead",
                       options={"xatol":1.e-8,"maxiter":2000})
        require(ans.success, "Jitter fit failed")
        K, err = nll(ans.x,True)
        print(f"{label:8s}  b+c+P40, profiled white noise   K = {K:.4f} ± {err:.4f} m/s")
        require(abs(K-expected)<.018,"White-noise velocity fit changed")
    return t, y, sig, inst, waves


def gp(t, y, sig, inst, waves, full=False, inner=False):
    """Numerical quadrature of the reference activity model.

    This version integrates each nuisance sinusoid directly into the dense
    covariance, including the optional 5.84 d amplitude. Signed and positive
    K priors have equal scale and are normalized separately.
    """
    power, reps = (17,8) if full else (12,4)
    X = np.column_stack([50.*np.eye(2)[inst], 5.*waves[:,:2]])
    if inner:
        X = np.column_stack([X,5.*waves[:,3]])
    base = X@X.T + np.diag(sig**2)
    delay = np.subtract.outer(t,t)
    dsq = delay**2
    ii = np.diag_indices(len(t))
    Y = np.asfortranarray(np.column_stack([y,waves[:,2]]))
    al, ah = ndtr([-23./9.,32./9.])
    draws = np.empty((reps,2**power,3))
    tag = "b+c+5.84" if inner else "b+c"
    print(f"Activity model {tag}, {reps} scrambled Sobol sets of {2**power:,} draws each",flush=True)
    for j in range(reps):
        points = qmc.Sobol(6, scramble=True, seed=939116+j).random_base2(power)
        variances = (3.*ndtri(.5+.5*np.clip(points[:,:3],1e-12,1.-1e-12)))**2
        decay = 7.*(400./7.)**points[:,3]
        rotation = 33.+9.*ndtri(al+(ah-al)*points[:,4])
        gamma = .3*20.**points[:,5]
        for i, v in enumerate(variances):
            exponent = (-.5/decay[i]**2)*dsq - gamma[i]*np.sin((np.pi/rotation[i])*delay)**2
            cov = base + v[2]*np.exp(exponent)
            cov[ii] += v[inst]
            L = cholesky(cov.T,lower=True,check_finite=False,overwrite_a=True)
            whitened = solve_triangular(L,Y,lower=True,check_finite=False)
            yy, yx, _, xx = (whitened.T@whitened).ravel()
            sd = 1./np.sqrt(xx+.04)
            mu = yx*sd*sd
            draws[j,i] = [-.5*yy-np.log(L.diagonal()).sum(),mu,sd]
        print("  set",j+1,"complete",flush=True)

    l0, mu, sd = draws.reshape(-1,3).T
    l1 = l0 + np.log(sd/5.) + .5*(mu/sd)**2
    lplus = l1 + np.log(2.) + log_ndtr(mu/sd)
    logbf = logsumexp(l1)-logsumexp(l0)
    logbfpos = logsumexp(lplus)-logsumexp(l0)
    # Equal-tail posterior including the negative side of the signed prior.
    w = softmax(l1)
    def cdf(k):
        return w @ ndtr((k-mu)/sd)
    lo, mid, hi = [brentq(lambda k:cdf(k)-u,-25.,25.) for u in (.16,.5,.84)]
    print(f"  signed K = {mid:.5f}  -{mid-lo:.5f} +{hi-mid:.5f} m/s,"
          f"  ln BF = {logbf:.5f},  positive-prior ln BF = {logbfpos:.5f}")
    if full:
        ref = (1.7440,5.3969,6.0900) if inner else (1.6087,4.3399,5.0329)
        require(np.allclose([mid,logbf,logbfpos],ref,rtol=0.,atol=.04),
                "Check differences in the Sobol engine, data and priors.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refetch",action="store_true",help="Check six public TESS FITS files against the extracts")
    ap.add_argument("--scan",action="store_true",help="Compile the C++ kernel and repeat the full blind box scan")
    choice = ap.add_mutually_exclusive_group()
    choice.add_argument("--quick",action="store_true",help="Small, approximate activity-noise integration")
    choice.add_argument("--gp",action="store_true",help="Full activity-noise integration, one million draws")
    ap.add_argument("--inner",action="store_true",help="Also run the optional 5.84-day model with --quick/--gp")
    args = ap.parse_args()
    if args.inner and not (args.quick or args.gp):
        ap.error("--inner needs --gp or --quick")
    hashes()
    if args.refetch:
        refetch()
    photometry(*discovery(args.scan))
    data = velocities()
    if args.quick or args.gp:
        gp(*data,full=args.gp)
        if args.inner:
            gp(*data,full=args.gp,inner=True)
    print("Checks complete. Reproduction of a signal does not establish planetary identity.")


if __name__ == "__main__":
    main()

