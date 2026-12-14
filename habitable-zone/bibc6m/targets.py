"""Target definitions and strict static/C6 blind-filter helpers."""

from __future__ import annotations

import re
from typing import Any

TARGETS: dict[str, dict[str, Any]] = {
    "EPIC_212596094": {
        "epic": "212596094",
        "epic_name": "EPIC 212596094",
        "tic": "772193",
        "tic_name": "TIC 772193",
        "gaia_id": "3616627892210910464",
        "twomass": "J13415843-1040383",
        "twomass_name": "2MASS J13415843-1040383",
        "ra_deg": 205.4934391,
        "dec_deg": -10.6773818,
        "p_hyp_d": 17.04802746,
    },
    "EPIC_212790999": {
        "epic": "212790999",
        "epic_name": "EPIC 212790999",
        "tic": "270467557",
        "tic_name": "TIC 270467557",
        "gaia_id": "3632722135397125504",
        "twomass": "J13463225-0548428",
        "twomass_name": "2MASS J13463225-0548428",
        "ra_deg": 206.6343961,
        "dec_deg": -5.8118985,
        "p_hyp_d": 21.727904,
    },
}

# Patterns that must be strictly excluded to preserve C17/other-K2/TESS/RV/spectra/timing blindness.
BLIND_EXCLUDE_PATTERNS = (
    re.compile(r"\btess\b", re.I),
    re.compile(r"\btoi[\s\-]?\d+", re.I),
    re.compile(r"\bctoi\b", re.I),
    re.compile(r"\bcampaign\s*17\b", re.I),
    re.compile(r"\bc17\b", re.I),
    re.compile(r"\bk2\s*c17\b", re.I),
    re.compile(r"\bradial\s+velocit", re.I),
    re.compile(r"\bspectroscop", re.I),
    re.compile(r"\bspectra\b", re.I),
    re.compile(r"\blight\s*curve", re.I),
    re.compile(r"\bffi\b", re.I),
    re.compile(r"\btiming\b", re.I),
    re.compile(r"\bttv\b", re.I),
    re.compile(r"\bmid-?transit\s+time", re.I),
    re.compile(r"\bephemeri", re.I),
)

# Forbidden column name tokens for VizieR / SIMBAD schemas (timing/epoch/RV/spectra/schedules/LCs)
FORBIDDEN_COL_PATTERNS = (
    re.compile(r"(^|_)t0($|_|\d)", re.I),
    re.compile(r"bjd|hjd|mjd|^jd$|_jd$|epoch|tmid|tmin|tobs|date|time", re.I),
    re.compile(r"(^|_)rv($|_)|vrad|radvel|radial_vel|vhelio|vsini|spec|lamost|apogee|galah|rave|segue", re.I),
    re.compile(r"lc$|lcurve|lightcurve|ffi|pixel|image|cutout|sched", re.I),
)


def is_blind_excluded_text(text: str) -> bool:
    if not text:
        return False
    return any(p.search(text) for p in BLIND_EXCLUDE_PATTERNS)


def is_forbidden_column(col_name: str, col_desc: str = "") -> bool:
    for p in FORBIDDEN_COL_PATTERNS:
        if p.search(col_name):
            return True
    low_desc = col_desc.lower()
    for bad in (
        "epoch",
        "bjd",
        "hjd",
        "mjd",
        "julian date",
        "time of",
        "mid-transit",
        "transit time",
        "radial velocity",
        "light curve",
        "spectrum",
        "spectra",
        "schedule",
    ):
        if bad in low_desc:
            return True
    return False
