"""Does a common background or pointing transient explain the older C5 single?"""
from pathlib import Path
import json

import numpy as np
import pandas as pd
from astropy.io import fits

from detector_211904757 import controls
from nearby_motion import local
from single211_history import OUT, TALK, setup, linear_fit, analyze, scale


def series_measure(a, anchors, profile, y, label, e, roll=False):
    t = a["t"]
    live = a["ok"] & np.isfinite(y) & (y > 0) & np.isfinite(t)
    count_level = np.nanmedian(y[live])
    bad = np.zeros(len(t), bool)
    high = 0
    if roll:
        live &= (abs(a["pos"]) < 3.).all(axis=1)
        x, v = a["pos"][live].T
        out, lev = local(t[live], y[live], x, v, days=.32, scale=.085, span=20., neighbors=64)
        corrected = np.full_like(t, np.nan)
        corrected[live] = out
        bad[live] = lev >= .25
        high = int((bad & (abs(t-profile[0])<.09)).sum())
    else:
        corrected = (y/count_level-1.) * 1.e6
    n = []
    for r in anchors:
        k = live & (abs(t-r.center)<.346) & (a["cad"] != r.cadence + 1)
        dt = t[k]-r.center
        if len(dt) < 13 or min(sum(dt < -.12), sum(dt > .12)) < 4:
            continue
        z = linear_fit(*analyze(dt + TALK, corrected[k], 1.), [TALK, *profile[1:3]])
        if z["support"] < .40:
            continue
        n.append(dict(cadence=r.cadence, actual=r.actual, depth=z["depth"], chi2=z["chi2"],
                      n=z["n"], amplitude=z["depth"] * count_level / 1.e6))
    table = pd.DataFrame(n)
    if not len(table) or not any(table.actual) or len(table) < 40:
        return []
    anchor = table[table.actual].iloc[0]
    others = table[~table.actual]
    center = others.depth.median()
    wid = scale(others.depth)
    gain = scale(others.amplitude)
    ratio = (anchor.depth-center)/wid
    chis = np.sqrt(anchor.chi2 / max(1, anchor.n-3))
    # Calibrate the apparent shape statistic by analogous surrounding windows.
    rms = np.sqrt(others.chi2 / np.maximum(1,others.n-3))
    return [dict(epic=e, method=label, roll=roll, high_in_core=high, count_level=count_level, reference=len(others),
                 depth_ppm=anchor.depth, depth_counts=anchor.amplitude, median_ppm=center,
                 sigma_ppm=wid, sigma_counts=gain, robust_z=ratio, higher=int((others.depth>=anchor.depth).sum()),
                 rms_ratio=chis/rms.median())]


def main():
    a = setup()[5]
    profile = json.loads((OUT/"profile.json").read_bytes())["adopted"]
    anchors = list(pd.read_csv(OUT/"reset_controls.csv").itertuples())
    assert Path("archive/combined/211904757/tpf_5.fits.gz.json").is_file()
    lo, bank, ids = controls(5)
    q = fits.getdata("archive/checks/211904757/mast_5.fits")
    flux, sky = q["SAP_FLUX"].astype(float), q["SAP_BKG"].astype(float)
    pdc = q["PDCSAP_FLUX"].astype(float)
    with fits.open("archive/combined/211904757/tpf_5.fits.gz", memmap=False) as h:
        mask = (h[2].data & 2) != 0
        raw = h[1].data["RAW_CNTS"][:,mask].astype(float).sum(axis=1)
    rows = []
    for label, y, roll in [("SAP",flux,False),("sky",sky,False),("SAP+sky",flux+sky,False),
                           ("PDC",pdc,False),("SAP",flux,True),("SAP+sky",flux+sky,True),("raw",raw,True)]:
        rows += series_measure(a, anchors, profile, y, label, 211904757, roll)
    print(pd.DataFrame(rows).round(2).to_string(index=False),flush=True)
    for i, (epic, x) in enumerate(zip(ids, bank)):
        for label, y, roll in [("PDC",x[0],False),("sky",x[4],False),("SAP",x[1],True)]:
            rows += series_measure(a, anchors, profile, y, label, epic, roll)
    table = pd.DataFrame(rows)
    table.to_csv(OUT/"background.csv",index=False)
    print(table[table.epic != 211904757].groupby("method").robust_z.agg(["size","min","median","max"]))


if __name__ == "__main__":
    main()
