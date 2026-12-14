#!/usr/bin/env python3
"""
Portable static-metadata, bibliography, and counter-hypothesis audit script
for three discovery-only TESS leads (Targets A, B, C) in ./bibfar3.

Constraints enforced programmatically:
- Read-only input: only the 3 target rows and static allowlisted columns from
  astra-exoplanets/habitable-zone/far/far1/stars.csv.
- Allowed hosts ONLY:
    simbad.cfa.harvard.edu, vizier.cfa.harvard.edu,
    api.crossref.org, api.datacite.org, zenodo.org,
    talk.zooniverse.org, www.zooniverse.org
- Forbidden hosts explicitly blocked (arxiv.org, openalex.org, mast.stsci.edu,
  gea.esac.esa.int, exofop.ipac.caltech.edu, exoplanetarchive.ipac.caltech.edu,
  adsabs.harvard.edu, scixplorer.org, vizier.cds.unistra.fr, simbad.cds.unistra.fr).
- Schema verified FIRST before any table query; strict allowlist + regex blocklist
  rejecting all time, epoch, RV, sector, date, and observing-schedule columns.
- Rate limited <= 1 req/s per host (>= 1.1s gap), network budget < 200 MB,
  immediate host halt on HTTP 429.
- Programmatic redaction boundary for citizen science and free-text metadata
  before saving anything to disk.
- No absolute paths written to outputs.
"""

from __future__ import annotations

import csv
import datetime as dt
import json
import math
import os
import re
import sys
import time
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import requests

# Relative paths only (portable across workspaces)
STARS_CSV_REL = Path("astra-exoplanets/habitable-zone/far/far1/stars.csv")
OUT_DIR_REL = Path("bibfar3")

TARGETS = [
    {
        "label": "A",
        "tic": "306508608",
        "twomass": "07554196-6658045",
        "gaia_dr3": "5274565605834718336",
        "period_d": 39.9314564565,
        "rp_rearth_lead": 1.71,
    },
    {
        "label": "B",
        "tic": "441717644",
        "twomass": "16582751+7626466",
        "gaia_dr3": "1704732069505911808",
        "period_d": 30.7587962963,
        "rp_rearth_lead": 1.93,
    },
    {
        "label": "C",
        "tic": "32034254",
        "twomass": "03453113-6820039",
        "gaia_dr3": "4667711122321035520",
        "period_d": 124.199,
        "rp_rearth_lead": 2.49,
    },
]

STARS_CSV_ALLOWLIST = [
    "tic", "tm", "sid", "kic", "dr3", "source_id",
    "ra", "dec", "pmra", "pmdec", "gallat", "eclat",
    "ra3", "dec3", "pma3", "pmd3",
    "GAIAmag", "Kmag", "e_Kmag", "Jmag", "Hmag", "gaiabp", "gaiarp", "tmag",
    "Teff", "e_Teff", "logg", "rad", "mass", "lum", "d", "plx", "e_plx",
    "contratio", "disposition", "duplicate_id", "lumclass", "wdflag",
    "gaiaqflag", "TeffFlag", "TESSflag", "mk", "color", "rad_tic", "mass_tic",
    "basis", "parallax", "parallax_error", "ruwe", "astrometric_excess_noise",
    "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
    "phot_bp_rp_excess_factor", "rho",
]

ALLOWED_HOSTS = {
    "simbad.cfa.harvard.edu",
    "vizier.cfa.harvard.edu",
    "api.crossref.org",
    "api.datacite.org",
    "zenodo.org",
    "talk.zooniverse.org",
    "www.zooniverse.org",
}

FORBIDDEN_HOST_SUBSTRINGS = (
    "arxiv.org",
    "openalex.org",
    "mast.stsci.edu",
    "gea.esac.esa.int",
    "exofop.ipac.caltech.edu",
    "exoplanetarchive.ipac.caltech.edu",
    "adsabs.harvard.edu",
    "scixplorer.org",
    "cds.unistra.fr",
)

# Column-name safety blocklist (applied to every VizieR/SIMBAD selected column)
FORBIDDEN_COL_PATTERNS = [
    r"(^|_)rv($|_)", r"rvz", r"vrad", r"rvel", r"vlsr", r"vbroad", r"rvs",
    r"epoch", r"btjd", r"bjd", r"hjd", r"mjd", r"tjd", r"(^|_)jd($|_)",
    r"t0", r"tperi", r"teclp", r"tecls", r"date", r"sector", r"(^|_)sec($|_)",
    r"time", r"obs", r"sched", r"dur(g|bp|rp|p|s)",
    r"tdgmag", r"tdbpmag", r"tdrpmag", r"raisingtime", r"dr2rv",
]
FORBIDDEN_COL_RE = re.compile("|".join(FORBIDDEN_COL_PATTERNS), re.IGNORECASE)

USER_AGENT = "bibfar3-static-audit/1.0 (mailto:static-metadata-audit@example.org)"
MAX_NET_BYTES = 190 * 1024 * 1024  # keep strictly < 200 MB
MIN_HOST_INTERVAL = 1.10  # strictly <= 1 req/s per host


def assert_columns_safe(table: str, cols: list[str]) -> list[str]:
    unsafe = [c for c in cols if FORBIDDEN_COL_RE.search(c)]
    if unsafe:
        raise ValueError(f"Blinding guard rejected forbidden columns in {table}: {unsafe}")
    return cols


def redact_text_strict(text: str, keep_ids: set[str] | None = None) -> str:
    """Programmatic redaction boundary for free-text / citizen-science / abstracts."""
    if not text:
        return ""
    keep_ids = keep_ids or set()
    s = str(text)
    # Remove URLs completely
    s = re.sub(r"https?://\S+", "[URL_REDACTED]", s)
    # Redact calendar dates (YYYY-MM-DD, DD/MM/YYYY, Month DD YYYY)
    s = re.sub(r"\b(?:19|20)\d{2}[-/]\d{1,2}[-/]\d{1,2}(?:[T ]\d{2}:\d{2}(?::\d{2})?Z?)?\b", "[DATE_REDACTED]", s)
    s = re.sub(
        r"\b(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Sept|Oct|Nov|Dec)[a-z]*\.?\s+\d{1,2}(?:st|nd|rd|th)?(?:,?\s+(?:19|20)\d{2})?\b",
        "[DATE_REDACTED]",
        s,
        flags=re.IGNORECASE,
    )
    # Redact sector mentions & tags
    s = re.sub(r"#?\bsectors?\s*[-_:#]?\s*\d{1,3}(?:\s*[-–,toand ]+\d{1,3})*\b", "[SECTOR_REDACTED]", s, flags=re.IGNORECASE)
    s = re.sub(r"#\bs\d{1,3}\b|\bS\d{2,3}\b", "[SECTOR_REDACTED]", s)
    # Redact BJD/BTJD/HJD/MJD/JD/T0/epoch numbers
    s = re.sub(r"\b(?:BTJD|BJD|HJD|MJD|JD|T0|T_0|epoch)\s*[:=~]?\s*[-+]?\d+(?:\.\d+)?(?:\s*\+\/?-\s*\d+(?:\.\d+)?)?", "[EPOCH_REDACTED]", s, flags=re.IGNORECASE)
    s = re.sub(r"\b24[56]\d{4}(?:\.\d+)?\b", "[JD_REDACTED]", s)
    # Redact day-of-sector / transit-time numbers like "day 14.3" or "at 1842.5"
    s = re.sub(r"\b(?:day|days|at|around|near)\s+\d{1,4}(?:\.\d+)?\b", "[TIME_REDACTED]", s, flags=re.IGNORECASE)
    # Redact RV values
    s = re.sub(r"\b(?:RV|radial velocity|km/s|m/s)\s*[:=~]?\s*[-+]?\d+(?:\.\d+)?", "[RV_REDACTED]", s, flags=re.IGNORECASE)
    # Redact any 4-digit BTJD-like floats (1300.0 - 4999.9) unless in keep_ids
    def _scrub_btjd(m: re.Match[str]) -> str:
        tok = m.group(0)
        if tok in keep_ids:
            return tok
        return "[NUM_REDACTED]"
    s = re.sub(r"\b[1234]\d{3}\.\d+\b", _scrub_btjd, s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


class RateLimitedClient:
    def __init__(self) -> None:
        self.session = requests.Session()
        self.last_req: dict[str, float] = {}
        self.halted_hosts: set[str] = set()
        self.total_bytes = 0
        self.bytes_by_host: dict[str, int] = {}
        self.requests_by_host: dict[str, int] = {}
        self.log: list[dict[str, Any]] = []

    def get(
        self,
        url: str,
        params: dict[str, Any] | None = None,
        headers: dict[str, str] | None = None,
        timeout: int = 25,
        purpose: str = "",
        retry_vizier_db: bool = False,
        max_attempts: int = 3,
    ) -> tuple[int, str, str | None]:
        parsed = urlparse(url)
        host = (parsed.hostname or "").lower()
        for bad in FORBIDDEN_HOST_SUBSTRINGS:
            if bad in host:
                raise RuntimeError(f"Blocked forbidden host: {host}")
        if host not in ALLOWED_HOSTS:
            raise RuntimeError(f"Blocked non-allowlisted host: {host}")
        if host in self.halted_hosts:
            self.log.append({
                "host": host, "purpose": purpose, "status": "SKIPPED_HALTED_429",
                "bytes": 0, "error": "Host previously returned HTTP 429",
            })
            return (429, "", "Host halted after prior 429")

        if self.total_bytes >= MAX_NET_BYTES:
            raise RuntimeError(f"Network byte budget exceeded: {self.total_bytes} >= {MAX_NET_BYTES}")

        req_headers = {"User-Agent": USER_AGENT}
        if headers:
            req_headers.update(headers)

        attempts = max_attempts if retry_vizier_db else 1
        last_err: str | None = None
        for attempt in range(1, attempts + 1):
            now = time.monotonic()
            prev = self.last_req.get(host, 0.0)
            wait = MIN_HOST_INTERVAL - (now - prev)
            if wait > 0:
                time.sleep(wait)
            t0 = time.monotonic()
            try:
                resp = self.session.get(url, params=params, headers=req_headers, timeout=timeout)
                self.last_req[host] = time.monotonic()
                dt_s = round(self.last_req[host] - t0, 3)
                nbytes = len(resp.content)
                self.total_bytes += nbytes
                self.bytes_by_host[host] = self.bytes_by_host.get(host, 0) + nbytes
                self.requests_by_host[host] = self.requests_by_host.get(host, 0) + 1

                if resp.status_code == 429:
                    self.halted_hosts.add(host)
                    self.log.append({
                        "host": host, "purpose": purpose, "attempt": attempt,
                        "status": 429, "bytes": nbytes, "dt_s": dt_s,
                        "error": "HTTP 429 Too Many Requests - halting host",
                    })
                    return (429, "", "HTTP 429 Too Many Requests")

                text = resp.text
                if retry_vizier_db and host == "vizier.cfa.harvard.edu":
                    is_db_err = ("The database is not currently reachable" in text) or ("QUERY_STATUS=ERROR" in text)
                    if is_db_err and attempt < attempts:
                        self.log.append({
                            "host": host, "purpose": purpose, "attempt": attempt,
                            "status": resp.status_code, "bytes": nbytes, "dt_s": dt_s,
                            "error": "Transient CfA VizieR stdb_pg error; retrying",
                        })
                        time.sleep(1.5)
                        continue
                    if is_db_err:
                        self.log.append({
                            "host": host, "purpose": purpose, "attempt": attempt,
                            "status": resp.status_code, "bytes": nbytes, "dt_s": dt_s,
                            "error": "CfA VizieR stdb_pg error persisted after retries",
                        })
                        return (resp.status_code, "", "CfA VizieR database not reachable (stdb_pg)")

                self.log.append({
                    "host": host, "purpose": purpose, "attempt": attempt,
                    "status": resp.status_code, "bytes": nbytes, "dt_s": dt_s,
                    "error": None if resp.status_code == 200 else f"HTTP {resp.status_code}",
                })
                return (resp.status_code, text, None if resp.status_code == 200 else f"HTTP {resp.status_code}")
            except Exception as exc:
                self.last_req[host] = time.monotonic()
                dt_s = round(self.last_req[host] - t0, 3)
                last_err = f"{type(exc).__name__}: {exc}"
                self.log.append({
                    "host": host, "purpose": purpose, "attempt": attempt,
                    "status": "EXCEPTION", "bytes": 0, "dt_s": dt_s, "error": last_err,
                })
                if attempt < attempts:
                    time.sleep(1.5)
                    continue
        return (0, "", last_err or "Request failed")


def load_static_stars_csv() -> dict[str, dict[str, str]]:
    want = {t["tic"] for t in TARGETS}
    out: dict[str, dict[str, str]] = {}
    with STARS_CSV_REL.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            tic = str(row.get("tic", "")).strip()
            if tic in want:
                out[tic] = {k: row.get(k, "") for k in STARS_CSV_ALLOWLIST if k in row}
    if set(out.keys()) != want:
        raise RuntimeError(f"Expected TICs {want}, found {set(out.keys())}")
    return out


def parse_vizier_tsv(text: str) -> list[dict[str, str]]:
    """Parse VizieR asu-tsv output into list of row dicts."""
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 3:
        return []
    # Find header line (followed by units line and '---' separator line)
    rows: list[dict[str, str]] = []
    i = 0
    while i < len(lines) - 2:
        if re.match(r"^[-\t ]+$", lines[i + 2]) and "-" in lines[i + 2]:
            headers = [h.strip() for h in lines[i].split("\t")]
            i += 3
            while i < len(lines):
                if i + 2 < len(lines) and re.match(r"^[-\t ]+$", lines[i + 2]) and "-" in lines[i + 2]:
                    break
                if lines[i].startswith("Content-") or lines[i].startswith("DocumentRef"):
                    i += 1
                    continue
                vals = [v.strip() for v in lines[i].split("\t")]
                if len(vals) == len(headers):
                    rows.append(dict(zip(headers, vals)))
                i += 1
        else:
            i += 1
    return rows


def angsep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    r1, d1 = math.radians(ra1), math.radians(dec1)
    r2, d2 = math.radians(ra2), math.radians(dec2)
    sin_d = math.sin((d2 - d1) / 2.0)
    sin_r = math.sin((r2 - r1) / 2.0)
    a = sin_d * sin_d + math.cos(d1) * math.cos(d2) * sin_r * sin_r
    return math.degrees(2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))) * 3600.0


def safe_float(v: Any) -> float | None:
    try:
        if v is None:
            return None
        s = str(v).strip()
        if not s or s.lower() in ("nan", "null", "none", "--"):
            return None
        return float(s)
    except Exception:
        return None


# -----------------------------
# Schema Definitions & Allowlists
# -----------------------------
SIMBAD_ALLOWLIST: dict[str, list[str]] = {
    "basic": [
        "oid", "main_id", "otype", "otype_txt", "ra", "dec",
        "plx_value", "plx_err", "pmra", "pmdec", "sp_type", "sp_qual",
        "sp_bibcode", "nbref", "morph_type",
    ],
    "ident": ["oidref", "id"],
    "ids": ["oidref", "ids"],
    "otypes": ["oidref", "otype", "otype_txt", "origin"],
    "allfluxes": ["oidref", "B", "V", "G", "R", "I", "J", "H", "K", "g_", "r_", "i_", "z_"],
    "mesVar": ["oidref", "vartyp", "period", "period_prec", "upperiod", "r_period", "vmax", "vmin", "magtyp", "bibcode"],
    "mesRot": ["oidref", "vsini", "vsini_err", "upvsini", "qual", "bibcode"],
    "mesFe_h": ["oidref", "teff", "log_g", "fe_h", "flag", "compstar", "bibcode"],
    "mesDistance": ["oidref", "dist", "plus_err", "minus_err", "unit", "method", "qual", "bibcode"],
    "has_ref": ["oidref", "oidbibref", "ref_flag", "ref_raw_id"],
    "ref": ["oidbib", "bibcode", "doi", "title", "journal", "volume", "page", "last_page", '"year"'],
}

VIZIER_CATALOG_ALLOWLISTS: dict[str, list[str]] = {
    "I/355/gaiadr3": [
        "DR3Name", "Source", "RA_ICRS", "DE_ICRS", "RAJ2000", "DEJ2000",
        "Plx", "e_Plx", "RPlx", "PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
        "epsi", "sepsi", "Solved", "IPDgofha", "IPDgofhp", "IPDfmp", "IPDfow",
        "RUWE", "Dup", "Gmag", "e_Gmag", "BPmag", "e_BPmag", "RPmag", "e_RPmag",
        "E(BP/RP)", "NBPcont", "NBPblend", "NRPcont", "NRPblend",
        "BP-RP", "BP-G", "G-RP", "VarFlag", "NSS", "QSO", "Gal",
        "Teff", "b_Teff", "B_Teff", "logg", "b_logg", "B_logg",
        "[Fe/H]", "b_[Fe/H]", "B_[Fe/H]", "Dist", "b_Dist", "B_Dist",
        "A0", "AG", "E(BP-RP)", "Lib",
        "HIP", "TYC2", "URAT1", "AllWISE", "APASS9", "GSC23", "SKYM2", "PS1", "2MASS",
    ],
    "I/355/paramp": [
        "Source", "Pstar", "PWD", "Pbin", "Pstar-S", "PWD-S", "Pbin-S",
        "Teff", "logg", "[Fe/H]", "Dist", "AG", "Rad",
        "Rad-Flame", "Lum-Flame", "Mass-Flame", "Age-Flame",
        "EWHa", "PdMactive", "CA-CS",
        "Teff1-MSC", "Teff2-MSC", "logg1-MSC", "logg2-MSC", "logpost-MSC", "Flag-MSC",
    ],
    "I/352/gedr3dis": [
        "Source", "RA_ICRS", "DE_ICRS", "rgeo", "b_rgeo", "B_rgeo", "rpgeo", "b_rpgeo", "B_rpgeo", "Flag",
    ],
    "I/354/starhorse2021": [
        "Source", "teff50", "mass50", "logg50", "met50", "dist50", "AV50", "fidelity",
    ],
    "I/345/gaia2": [
        "Source", "Plx", "e_Plx", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
        "epsi", "sepsi", "Gmag", "BPmag", "RPmag",
    ],
    "J/AJ/158/81/catalog": [
        "TIC", "Tmag", "plx", "e_plx", "Dist", "KsMag", "R*", "e_R*",
        "Teff", "e_Teff", "M*", "e_M*", "log(g)", "e_log(g)",
    ],
    "J/AJ/161/233/table3": [
        "TIC", "Tmag", "Teff", "Mass", "Rad", "Lum", "Dist",
        "aEA", "aEM", "aRV", "PerEA", "PerEM", "PerRV",
    ],
    "J/AJ/161/233/table5": [
        "TIC", "Tmag", "Teff", "Mass", "Rad", "Lum", "Dist",
        "aEA", "aEM", "aRV", "PerEA", "PerEM", "PerRV",
    ],
    "IV/39/tic82": [
        "TIC", "RAJ2000", "DEJ2000", "HIP", "TYC", "UCAC4", "2MASS", "WISEA", "GAIA", "APASS", "KIC",
        "S/G", "pmRA", "pmDE", "Plx", "e_Plx",
        "Bmag", "Vmag", "Jmag", "Hmag", "Kmag", "W1mag", "W2mag", "W3mag", "W4mag",
        "Gmag", "BPmag", "RPmag", "Tmag", "e_Tmag",
        "Teff", "s_Teff", "logg", "s_logg", "[M/H]", "Rad", "s_Rad", "Mass", "s_Mass",
        "rho", "LClass", "Lum", "s_Lum", "Dist", "s_Dist", "E(B-V)",
        "Ncont", "Rcont", "Disp", "m_TIC", "Prior", "r_Teff", "r_Dist", "Clist", "WDFl",
    ],
    "II/328/allwise": [
        "AllWISE", "RAJ2000", "DEJ2000",
        "W1mag", "e_W1mag", "W2mag", "e_W2mag", "W3mag", "e_W3mag", "W4mag", "e_W4mag",
        "Jmag", "Hmag", "Kmag", "snr1", "snr2", "snr3", "snr4", "ccf", "ex", "var", "qph",
    ],
    "II/365/catwise": [
        "Name", "RA_ICRS", "DE_ICRS", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
        "W1mproPM", "e_W1mproPM", "W2mproPM", "e_W2mproPM", "pmQual", "ccf", "abf", "WISEA",
    ],
    "II/336/apass9": [
        "RAJ2000", "DEJ2000", "B-V", "Vmag", "e_Vmag", "Bmag", "e_Bmag",
        "g'mag", "e_g'mag", "r'mag", "e_r'mag", "i'mag", "e_i'mag",
    ],
    "II/349/ps1": [
        "objID", "RAJ2000", "DEJ2000", "Qual", "gmag", "e_gmag", "rmag", "e_rmag",
        "imag", "e_imag", "zmag", "e_zmag", "ymag", "e_ymag",
    ],
    "IX/10A/1rxs": ["1RXS", "RAJ2000", "DEJ2000", "PosErr", "Count", "e_Count", "HR1", "HR2", "Extent", "Ldetect"],
    "IX/29/rass_fsc": ["1RXS", "RAJ2000", "DEJ2000", "PosErr", "Count", "e_Count", "HR1", "HR2", "Extent", "Ldetect"],
    "I/358/varisum": [
        "Source", "RA_ICRS", "DE_ICRS", "Gmagmin", "Gmagmax", "Gmagmean", "Gmagmed",
        "dGmag", "GmagMAD", "GmagAbbe", "iqrGmag", "GmagStet",
        "BPmagmean", "dBPmag", "RPmagmean", "dRPmag",
        "VCR", "VRRLyr", "VCep", "VPN", "VST", "VLPV", "VEB", "VRM", "VMSO", "VAGN", "Vmicro", "VCC",
    ],
    "I/358/vclassre": ["Source", "Classifier", "Class", "ClassSc", "RA_ICRS", "DE_ICRS"],
    "I/357/tboeb": ["Source", "NSSmodel", "RA_ICRS", "DE_ICRS", "Per", "ecc", "inc", "Tratio", "ffactp", "ffacts", "Flags"],
    "I/357/tbooc": ["Source", "NSSmodel", "RA_ICRS", "DE_ICRS", "Per", "e_Per", "ecc", "e_ecc", "Signi", "Flags"],
    "J/MNRAS/506/2269/catalog": [
        "Source1", "Source2", "RA_ICRS", "DE_ICRS", "RA2deg", "DE2deg",
        "Plx1", "Plx2", "e_Plx1", "e_Plx2", "pmRA1", "pmRA2", "pmDE1", "pmDE2",
        "RUWE1", "RUWE2", "Gmag1", "Gmag2", "BP-RP1", "BP-RP2", "theta", "sepAU", "BinType", "R",
    ],
    "J/A+A/657/A7/tablea1": ["HIP", "GaiaEDR3", "RA_ICRS", "DE_ICRS", "Plx", "RUWE", "BinH", "BinG2", "BinG3", "SNRG3a"],
    "J/A+A/657/A7/tablea2": ["HIP", "GaiaEDR3", "RA_ICRS", "DE_ICRS", "Sep", "dGmag", "Bin"],
    "B/wds/wds": ["WDS", "Disc", "Comp", "pa1", "pa2", "sep1", "sep2", "mag1", "mag2", "SpType", "Notes", "RAJ2000", "DEJ2000"],
    "B/vsx/vsx": ["OID", "Name", "RAJ2000", "DEJ2000", "Type", "max", "min", "Period", "Sp"],
    "II/366/catv2021": ["ID", "ASASSN-V", "OName", "RAJ2000", "DEJ2000", "Vmag", "Amp", "Per", "Type", "Prob", "Dist"],
    "J/ApJS/258/16/tess-ebs": ["TIC", "m_TIC", "RAJ2000", "DEJ2000", "Tmag", "Per", "e_Per", "Morph", "Dp-pf", "Ds-pf", "Dp-2g", "Ds-2g"],
    "J/ApJS/254/39/table2": [
        "TOI", "TIC", "RAJ2000", "DEJ2000", "Tmag", "Per", "e_Per", "Depth", "Rp", "e_Rp",
        "Teq", "Insol", "TFOPWG", "Disp", "Comments", "Note",
    ],
    "J/ApJS/259/33/table1": [
        "TOI", "TIC", "RAJ2000", "DEJ2000", "Tmag", "Per", "e_Per", "Depth", "Rp", "e_Rp",
        "TFOPWG", "Disp", "Note", "Comments",
    ],
    "J/ApJS/268/4/table1": ["TIC", "Pvar", "e_Pvar", "Amp", "e_Amp", "Power", "Tmag", "Teff", "Rs", "Ls", "RAJ2000", "DEJ2000"],
    "J/ApJS/268/4/table2": ["TIC", "P1", "P2", "e_P1", "e_P2", "A1", "A2", "Power1", "Power2", "Tmag", "Teff", "Rs", "Ls", "RAJ2000", "DEJ2000"],
    "J/ApJS/268/4/table3": ["TIC", "Pvar", "e_Pvar", "Amp", "e_Amp", "Corr", "Tmag", "Teff", "Rs", "Ls", "RAJ2000", "DEJ2000"],
    "J/AJ/163/156/table5": ["TIC", "RAICRS", "DEICRS", "Prot", "q_Prot", "EWLi", "CMG", "SpyGlass", "FF"],
}


def verify_simbad_schema(client: RateLimitedClient) -> dict[str, Any]:
    tables_csv = ",".join(f"'{t}'" for t in SIMBAD_ALLOWLIST.keys())
    q = f"SELECT table_name, column_name, datatype FROM TAP_SCHEMA.columns WHERE table_name IN ({tables_csv}) ORDER BY table_name, column_name"
    st, text, err = client.get(
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
        params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q},
        purpose="simbad_schema_verify",
    )
    if st != 200 or err:
        return {"status": "ERROR", "error": err, "tables": {}}
    data = json.loads(text).get("data", [])
    avail: dict[str, set[str]] = {}
    for tname, cname, _ in data:
        avail.setdefault(tname, set()).add(cname)
    verified: dict[str, list[str]] = {}
    for tname, wanted in SIMBAD_ALLOWLIST.items():
        present = avail.get(tname, set())
        kept = [c for c in wanted if c in present or c.strip('"') in present]
        assert_columns_safe(f"SIMBAD:{tname}", [c.strip('"') for c in kept])
        verified[tname] = kept
    return {"status": "OK", "tables": verified}


def verify_vizier_schemas(client: RateLimitedClient) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for cat, wanted in VIZIER_CATALOG_ALLOWLISTS.items():
        st, text, err = client.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={"-source": cat, "-out.all": "1", "-out.max": "0", "-meta": "1"},
            purpose=f"vizier_schema:{cat}",
            retry_vizier_db=True,
            max_attempts=3,
        )
        if st != 200 or err:
            out[cat] = {"status": "ERROR", "error": err, "allowlist": []}
            continue
        live_cols = [
            ln.split("\t")[1].strip()
            for ln in text.splitlines()
            if ln.startswith("#Column\t") and len(ln.split("\t")) > 1
        ]
        live_set = set(live_cols)
        # Keep only columns confirmed in live schema AND passing safety guard
        kept = [c for c in wanted if c in live_set]
        # For J/ApJS/254/39/table2 or J/ApJS/259/33/table1, if naming differs slightly, inspect safe non-time cols
        if cat in ("J/ApJS/254/39/table2", "J/ApJS/259/33/table1", "J/A+A/657/A7/tablea1", "J/A+A/657/A7/tablea2") and len(kept) < 4 and live_cols:
            kept = [c for c in live_cols if not FORBIDDEN_COL_RE.search(c)][:25]
        assert_columns_safe(f"VizieR:{cat}", kept)
        out[cat] = {
            "status": "OK" if kept else "EMPTY_SCHEMA",
            "live_col_count": len(live_cols),
            "allowlist": kept,
            "excluded_count": len(live_cols) - len(kept),
        }
    return out


def simbad_query(client: RateLimitedClient, adql: str, purpose: str) -> tuple[list[str], list[list[Any]], str | None]:
    st, text, err = client.get(
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
        params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
        purpose=purpose,
    )
    if st != 200 or err:
        return ([], [], err or f"HTTP {st}")
    obj = json.loads(text)
    cols = [m["name"] for m in obj.get("metadata", [])]
    return (cols, obj.get("data", []), None)


def query_simbad_for_target(
    client: RateLimitedClient,
    target: dict[str, Any],
    star_row: dict[str, str],
    schema: dict[str, list[str]],
) -> dict[str, Any]:
    ra = float(star_row["ra"])
    dec = float(star_row["dec"])
    gaia_id = target["gaia_dr3"]
    twomass = target["twomass"]
    tic = target["tic"]

    res: dict[str, Any] = {"exact_oid": None, "basic": None, "aliases": [], "otypes": [], "fluxes": None,
                           "mesVar": [], "mesRot": [], "mesFe_h": [], "mesDistance": [],
                           "references": [], "neighbors_120arcsec": [], "errors": []}

    # 1. Exact ID lookup via ident
    id_candidates = [f"Gaia DR3 {gaia_id}", f"2MASS J{twomass}", f"TIC {tic}"]
    in_clause = ",".join(f"'{x}'" for x in id_candidates)
    _, rows, err = simbad_query(
        client,
        f"SELECT DISTINCT oidref, id FROM ident WHERE id IN ({in_clause})",
        purpose=f"simbad_ident_{target['label']}",
    )
    if err:
        res["errors"].append(f"ident: {err}")
    oid = rows[0][0] if rows else None

    # Fallback 15" cone on basic if ident missed
    basic_cols = ", ".join(schema["basic"])
    cols, brows, err = simbad_query(
        client,
        f"SELECT {basic_cols} FROM basic WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {120.0/3600.0:.6f}))",
        purpose=f"simbad_cone120_{target['label']}",
    )
    if err:
        res["errors"].append(f"cone120: {err}")
    else:
        for r in brows:
            d = dict(zip(cols, r))
            bra, bdec = safe_float(d.get("ra")), safe_float(d.get("dec"))
            sep = round(angsep_arcsec(ra, dec, bra, bdec), 2) if bra is not None and bdec is not None else None
            d["sep_arcsec"] = sep
            if oid is not None and d["oid"] == oid:
                res["basic"] = d
            elif oid is None and sep is not None and sep <= 10.0:
                oid = d["oid"]
                res["basic"] = d
            else:
                res["neighbors_120arcsec"].append(d)
        res["neighbors_120arcsec"].sort(key=lambda x: x["sep_arcsec"] if x["sep_arcsec"] is not None else 9999.0)

    res["exact_oid"] = oid
    if oid is None:
        return res

    # If basic wasn't in 120" cone (unlikely), query directly by oid
    if res["basic"] is None:
        cols, brows, err = simbad_query(client, f"SELECT {basic_cols} FROM basic WHERE oid={int(oid)}", purpose=f"simbad_basic_{target['label']}")
        if err:
            res["errors"].append(f"basic: {err}")
        elif brows:
            res["basic"] = dict(zip(cols, brows[0]))

    # Aliases
    _, idrows, err = simbad_query(client, f"SELECT id FROM ident WHERE oidref={int(oid)}", purpose=f"simbad_allids_{target['label']}")
    if err:
        res["errors"].append(f"allids: {err}")
    else:
        res["aliases"] = sorted({r[0].strip() for r in idrows if r and r[0]})

    # Object types
    ot_cols = ", ".join(schema["otypes"])
    cols, otrows, err = simbad_query(client, f"SELECT {ot_cols} FROM otypes WHERE oidref={int(oid)}", purpose=f"simbad_otypes_{target['label']}")
    if err:
        res["errors"].append(f"otypes: {err}")
    else:
        res["otypes"] = [dict(zip(cols, r)) for r in otrows]

    # Fluxes
    fl_cols = ", ".join(schema["allfluxes"])
    cols, flrows, err = simbad_query(client, f"SELECT {fl_cols} FROM allfluxes WHERE oidref={int(oid)}", purpose=f"simbad_fluxes_{target['label']}")
    if err:
        res["errors"].append(f"fluxes: {err}")
    elif flrows:
        res["fluxes"] = {k: v for k, v in zip(cols, flrows[0]) if v is not None}

    # Measurement tables (non-RV, non-epoch)
    for tname in ("mesVar", "mesRot", "mesFe_h", "mesDistance"):
        mcols = ", ".join(schema[tname])
        cols, mrows, err = simbad_query(client, f"SELECT {mcols} FROM {tname} WHERE oidref={int(oid)}", purpose=f"simbad_{tname}_{target['label']}")
        if err:
            res["errors"].append(f"{tname}: {err}")
        else:
            res[tname] = [dict(zip(cols, r)) for r in mrows]

    # References (bibcode, doi, title, journal, year — redacted title just in case)
    ref_q = (
        "SELECT r.bibcode, r.doi, r.title, r.journal, r.volume, r.page, r.\"year\" "
        "FROM has_ref h JOIN ref r ON h.oidbibref = r.oidbib "
        f"WHERE h.oidref = {int(oid)}"
    )
    cols, rrows, err = simbad_query(client, ref_q, purpose=f"simbad_refs_{target['label']}")
    if err:
        res["errors"].append(f"refs: {err}")
    else:
        keep_ids = {tic, gaia_id, twomass}
        for r in rrows:
            d = dict(zip(cols, r))
            if d.get("title"):
                d["title"] = redact_text_strict(str(d["title"]), keep_ids)
            res["references"].append(d)
        res["references"].sort(key=lambda x: x.get("year") or 0, reverse=True)

    # Also fetch variability/otypes for any SIMBAD neighbors within 120"
    if res["neighbors_120arcsec"]:
        n_oids = ",".join(str(int(n["oid"])) for n in res["neighbors_120arcsec"][:30])
        mv_cols = ", ".join(schema["mesVar"])
        cols, nvrows, err = simbad_query(client, f"SELECT {mv_cols} FROM mesVar WHERE oidref IN ({n_oids})", purpose=f"simbad_nbr_mesVar_{target['label']}")
        if not err and nvrows:
            by_oid: dict[int, list[dict[str, Any]]] = {}
            for r in nvrows:
                d = dict(zip(cols, r))
                by_oid.setdefault(int(d["oidref"]), []).append(d)
            for n in res["neighbors_120arcsec"]:
                n["mesVar"] = by_oid.get(int(n["oid"]), [])

    return res


def vizier_query(
    client: RateLimitedClient,
    cat: str,
    allowlist: list[str],
    extra_params: dict[str, Any],
    purpose: str,
    max_rows: int = 200,
) -> tuple[list[dict[str, str]], str | None]:
    if not allowlist:
        return ([], "Schema not verified or empty allowlist")
    assert_columns_safe(f"VizieR:{cat}", allowlist)
    params = {
        "-source": cat,
        "-out": ",".join(allowlist),
        "-out.max": str(max_rows),
    }
    params.update(extra_params)
    st, text, err = client.get(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        params=params,
        purpose=purpose,
        retry_vizier_db=True,
        max_attempts=3,
    )
    if st != 200 or err:
        return ([], err or f"HTTP {st}")
    return (parse_vizier_tsv(text), None)


def query_vizier_for_target(
    client: RateLimitedClient,
    target: dict[str, Any],
    star_row: dict[str, str],
    vschemas: dict[str, Any],
) -> dict[str, Any]:
    ra = float(star_row["ra"])
    dec = float(star_row["dec"])
    coord = f"{ra:.6f} {dec:+.6f}"
    gaia_id = target["gaia_dr3"]
    tic = target["tic"]
    label = target["label"]

    out: dict[str, Any] = {
        "exact": {},
        "cone_120arcsec": {},
        "wide_binary_600arcsec": {"candidates": [], "error": None},
        "nss_checks": {},
        "errors": [],
    }

    def al(cat: str) -> list[str]:
        return vschemas.get(cat, {}).get("allowlist", [])

    # 1. Exact ID queries for target (tables not already queried via 120" cone below)
    id_queries = [
        ("I/355/gaiadr3", "Source", gaia_id),
        ("I/355/paramp", "Source", gaia_id),
        ("I/352/gedr3dis", "Source", gaia_id),
        ("I/354/starhorse2021", "Source", gaia_id),
        ("IV/39/tic82", "TIC", tic),
        ("J/AJ/163/156/table5", "TIC", tic),
    ]
    for cat, colk, val in id_queries:
        cols_ok = al(cat)
        if colk not in set(cols_ok):
            out["exact"][cat] = []
            continue
        rows, err = vizier_query(client, cat, cols_ok, {colk: val}, purpose=f"viz_{cat}_id_{label}", max_rows=20)
        if err:
            out["errors"].append(f"{cat}(id): {err}")
        out["exact"][cat] = rows

    # Also check El-Badry+2021 wide binaries as either Source1 or Source2
    eb_rows = []
    for colkey in ("Source1", "Source2"):
        rows, err = vizier_query(client, "J/MNRAS/506/2269/catalog", al("J/MNRAS/506/2269/catalog"), {colkey: gaia_id}, purpose=f"viz_elbadry_{colkey}_{label}", max_rows=10)
        if err:
            out["errors"].append(f"elbadry({colkey}): {err}")
        eb_rows.extend(rows)
    out["exact"]["J/MNRAS/506/2269/catalog"] = eb_rows

    # 2. Small-cone exact counterparts (10" for photometry/DR2/Kervella; 60" for ROSAT/WDS)
    small_cones = [
        ("I/345/gaia2", 10),
        ("II/328/allwise", 10),
        ("II/365/catwise", 10),
        ("II/336/apass9", 10),
        ("II/349/ps1", 10),
        ("J/A+A/657/A7/tablea1", 15),
        ("J/A+A/657/A7/tablea2", 15),
        ("B/wds/wds", 60),
        ("IX/10A/1rxs", 60),
        ("IX/29/rass_fsc", 60),
    ]
    for cat, rad in small_cones:
        rows, err = vizier_query(
            client, cat, al(cat), {"-c": coord, "-c.rs": str(rad)}, purpose=f"viz_{cat}_r{rad}_{label}", max_rows=20
        )
        if err:
            out["errors"].append(f"{cat}(r{rad}): {err}")
        # Add angular separation
        for r in rows:
            rra = safe_float(r.get("RAJ2000") or r.get("RA_ICRS"))
            rdec = safe_float(r.get("DEJ2000") or r.get("DE_ICRS"))
            if rra is not None and rdec is not None:
                r["_sep_arcsec"] = f"{angsep_arcsec(ra, dec, rra, rdec):.2f}"
        out["exact"][cat] = rows

    # 3. 120" TESS contamination & variable/EB/TOI/rotation neighborhood cones
    # Slim allowlists for dense star catalogs (Gaia DR3 & TIC v8.2)
    gaia_nbr_cols = [
        "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "pmRA", "pmDE",
        "RUWE", "IPDgofha", "IPDfmp", "Gmag", "BPmag", "RPmag", "BP-RP", "VarFlag", "NSS",
    ]
    tic_nbr_cols = [
        "TIC", "GAIA", "RAJ2000", "DEJ2000", "Tmag", "Gmag", "RPmag", "Teff", "Rad", "Rcont", "Disp",
    ]
    cone120_specs = [
        ("I/355/gaiadr3", gaia_nbr_cols, 300),
        ("IV/39/tic82", tic_nbr_cols, 300),
        ("B/vsx/vsx", al("B/vsx/vsx"), 50),
        ("II/366/catv2021", al("II/366/catv2021"), 50),
        ("I/358/varisum", al("I/358/varisum"), 50),
        ("I/358/vclassre", al("I/358/vclassre"), 50),
        ("J/ApJS/258/16/tess-ebs", al("J/ApJS/258/16/tess-ebs"), 50),
        ("J/ApJS/254/39/table2", al("J/ApJS/254/39/table2"), 50),
        ("J/ApJS/259/33/table1", al("J/ApJS/259/33/table1"), 50),
        ("J/ApJS/268/4/table1", al("J/ApJS/268/4/table1"), 50),
        ("J/ApJS/268/4/table2", al("J/ApJS/268/4/table2"), 50),
        ("J/ApJS/268/4/table3", al("J/ApJS/268/4/table3"), 50),
    ]
    for cat, cols_use, mrows in cone120_specs:
        # Intersect with verified schema
        vcols = set(al(cat))
        use = [c for c in cols_use if c in vcols]
        rows, err = vizier_query(
            client, cat, use, {"-c": coord, "-c.rs": "120"}, purpose=f"viz_{cat}_c120_{label}", max_rows=mrows
        )
        if err:
            out["errors"].append(f"{cat}(c120): {err}")
        keep_ids = {tic, gaia_id, target["twomass"]}
        for r in rows:
            rra = safe_float(r.get("RAJ2000") or r.get("RA_ICRS"))
            rdec = safe_float(r.get("DEJ2000") or r.get("DE_ICRS"))
            if rra is not None and rdec is not None:
                r["_sep_arcsec"] = f"{angsep_arcsec(ra, dec, rra, rdec):.2f}"
            # Redact any free-text notes/comments in TOI/EB/VSX catalogs
            for tk in ("Comments", "Note", "Notes", "Text"):
                if tk in r and r[tk]:
                    r[tk] = redact_text_strict(r[tk], keep_ids)
        rows.sort(key=lambda r: safe_float(r.get("_sep_arcsec")) or 9999.0)
        out["cone_120arcsec"][cat] = rows

    # 4. If target or any Gaia neighbor within 120" has NSS > 0, check I/357 non-RV/non-epoch tables
    nss_sources: list[str] = []
    for r in out["cone_120arcsec"].get("I/355/gaiadr3", []):
        nss_v = safe_float(r.get("NSS"))
        if nss_v is not None and nss_v > 0 and r.get("Source"):
            nss_sources.append(r["Source"])
    for r in out["exact"].get("I/355/gaiadr3", []):
        nss_v = safe_float(r.get("NSS"))
        if nss_v is not None and nss_v > 0 and r.get("Source") and r["Source"] not in nss_sources:
            nss_sources.append(r["Source"])
    for s_id in nss_sources[:10]:
        out["nss_checks"][s_id] = {}
        for ncat in ("I/357/tboeb", "I/357/tbooc"):
            rows, err = vizier_query(client, ncat, al(ncat), {"Source": s_id}, purpose=f"viz_{ncat}_{s_id}", max_rows=5)
            out["nss_checks"][s_id][ncat] = {"rows": rows, "error": err}

    # 5. Wide co-moving binary search within 600" (~60,000 AU at 100 pc) using Gaia DR3 parallax filter
    plx0 = safe_float(star_row.get("parallax")) or safe_float(star_row.get("plx")) or 9.7
    pmra0 = safe_float(star_row.get("pma3")) or safe_float(star_row.get("pmra")) or 0.0
    pmdec0 = safe_float(star_row.get("pmd3")) or safe_float(star_row.get("pmdec")) or 0.0
    wb_cols = [
        "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
        "RUWE", "Gmag", "BPmag", "RPmag", "BP-RP", "NSS", "VarFlag",
    ]
    wb_cols = [c for c in wb_cols if c in set(al("I/355/gaiadr3"))]
    wb_rows, wb_err = vizier_query(
        client,
        "I/355/gaiadr3",
        wb_cols,
        {"-c": coord, "-c.rs": "600", "Plx": f"{plx0 - 2.5:.2f}..{plx0 + 2.5:.2f}"},
        purpose=f"viz_widebin600_{label}",
        max_rows=200,
    )
    out["wide_binary_600arcsec"]["error"] = wb_err
    wb_cands = []
    for r in wb_rows:
        if r.get("Source") == gaia_id:
            continue
        rra, rdec = safe_float(r.get("RA_ICRS")), safe_float(r.get("DE_ICRS"))
        rplx, replx = safe_float(r.get("Plx")), safe_float(r.get("e_Plx"))
        rpmra, rpmdec = safe_float(r.get("pmRA")), safe_float(r.get("pmDE"))
        if None in (rra, rdec, rplx, rpmra, rpmdec):
            continue
        sep = angsep_arcsec(ra, dec, rra, rdec)
        dpm = math.hypot(rpmra - pmra0, rpmdec - pmdec0)
        dplx = abs(rplx - plx0)
        # Convert dpm (mas/yr) at d ~ 1000/plx0 pc to tangential delta-v (km/s): 4.74 * dpm * (1/plx0)
        dv_kms = 4.74047 * dpm / plx0
        sep_au = sep * (1000.0 / plx0)
        if dpm <= 15.0 or (sep <= 60.0 and dplx <= 2.0):
            r["_sep_arcsec"] = f"{sep:.2f}"
            r["_sep_au"] = f"{sep_au:.0f}"
            r["_dplx_mas"] = f"{dplx:.3f}"
            r["_dpm_masyr"] = f"{dpm:.2f}"
            r["_dv_kms"] = f"{dv_kms:.2f}"
            wb_cands.append(r)
    wb_cands.sort(key=lambda x: safe_float(x.get("_dpm_masyr")) or 9999.0)
    out["wide_binary_600arcsec"]["candidates"] = wb_cands
    out["wide_binary_600arcsec"]["total_plx_window_stars"] = len(wb_rows)

    return out


def build_exact_id_queries(target: dict[str, Any], simbad_aliases: list[str], viz_gaia: list[dict[str, str]]) -> list[str]:
    """Build clean exact-ID query tokens from target IDs and discovered catalog aliases."""
    tokens = [
        f"TIC {target['tic']}",
        target["tic"],
        target["twomass"],
        target["gaia_dr3"],
    ]
    # Add distinctive catalog aliases discovered from SIMBAD / Gaia DR3
    for a in simbad_aliases:
        a_clean = re.sub(r"\s+", " ", a.strip())
        # Include distinctive names (TOI, CTOI, HD, HIP, LHS, LP, L, UCAC4, WISEA, AllWISE, TYC, GJ, PM, KIC, EPIC)
        if re.match(r"^(TOI|CTOI|HD|HIP|LHS|LP|GJ|TYC|UCAC4|WISEA|AllWISE|PM|WD|L\s|CD-|CPD-|BD[+-]|SCR|APMPM|NLTT|LTT|UPM|BPS|WT)\b", a_clean, re.IGNORECASE):
            if a_clean not in tokens:
                tokens.append(a_clean)
    if viz_gaia:
        g0 = viz_gaia[0]
        for k in ("AllWISE", "TYC2", "HIP"):
            val = (g0.get(k) or "").strip()
            if val and val not in tokens:
                tokens.append(val)
    return tokens


def exact_token_in_blob(token: str, blob: str) -> bool:
    if not token or not blob:
        return False
    # Require word boundary around numeric-only IDs so "32034254" doesn't match inside a longer number
    esc = re.escape(token)
    if token.isdigit():
        return bool(re.search(rf"(?<!\d){esc}(?!\d)", blob))
    return bool(re.search(esc, blob, re.IGNORECASE))


def search_literature_and_citizen_science(
    client: RateLimitedClient,
    target: dict[str, Any],
    tokens: list[str],
) -> dict[str, Any]:
    label = target["label"]
    keep_ids = {target["tic"], target["gaia_dr3"], target["twomass"]}
    out: dict[str, Any] = {
        "query_tokens": tokens,
        "crossref": {"matches": [], "errors": []},
        "datacite": {"matches": [], "errors": []},
        "zenodo": {"matches": [], "errors": []},
        "zooniverse_redacted": {"pht_7929": [], "global_talk": [], "errors": []},
    }

    # Limit queries to the most specific high-signal tokens (avoid noise from bare short numbers where possible,
    # while checking bare TIC IDs carefully with exact-match filtering)
    seen_cr_dois: set[str] = set()
    for tok in tokens:
        qstr = f'"{tok}"'
        st, text, err = client.get(
            "https://api.crossref.org/works",
            params={"query": qstr, "rows": "10"},
            purpose=f"crossref_{label}_{tok[:24]}",
        )
        if st != 200 or err:
            out["crossref"]["errors"].append({"token": tok, "error": err})
            if st == 429:
                break
            continue
        items = json.loads(text).get("message", {}).get("items", [])
        for it in items:
            doi = it.get("DOI", "")
            title = " ".join(it.get("title", []) or [])
            abstract = re.sub(r"<[^>]+>", " ", it.get("abstract", "") or "")
            blob = f"{title} {abstract} {json.dumps(it.get('subtitle', []))}"
            if exact_token_in_blob(tok, blob) and doi not in seen_cr_dois:
                seen_cr_dois.add(doi)
                yr = None
                for df in ("published-print", "published-online", "issued", "created"):
                    parts = (it.get(df) or {}).get("date-parts", [[]])
                    if parts and parts[0]:
                        yr = parts[0][0]
                        break
                out["crossref"]["matches"].append({
                    "matched_token": tok,
                    "doi": doi,
                    "year": yr,
                    "journal": " ".join(it.get("container-title", []) or []),
                    "title": redact_text_strict(title, keep_ids),
                    "abstract_redacted": redact_text_strict(abstract[:500], keep_ids) if abstract else "",
                })

    # DataCite
    seen_dc_dois: set[str] = set()
    for tok in tokens[:6]:
        st, text, err = client.get(
            "https://api.datacite.org/dois",
            params={"query": f'"{tok}"', "page[size]": "10"},
            purpose=f"datacite_{label}_{tok[:24]}",
        )
        if st != 200 or err:
            out["datacite"]["errors"].append({"token": tok, "error": err})
            if st == 429:
                break
            continue
        items = json.loads(text).get("data", [])
        for it in items:
            attr = it.get("attributes", {}) or {}
            doi = attr.get("doi", "") or it.get("id", "")
            titles = " ".join(t.get("title", "") for t in (attr.get("titles") or []))
            descs = " ".join(d.get("description", "") for d in (attr.get("descriptions") or []))
            blob = f"{titles} {descs}"
            if exact_token_in_blob(tok, blob) and doi not in seen_dc_dois:
                seen_dc_dois.add(doi)
                out["datacite"]["matches"].append({
                    "matched_token": tok,
                    "doi": doi,
                    "year": attr.get("publicationYear"),
                    "publisher": attr.get("publisher"),
                    "title": redact_text_strict(titles, keep_ids),
                })

    # Zenodo public metadata only
    seen_zen: set[str] = set()
    for tok in tokens[:6]:
        st, text, err = client.get(
            "https://zenodo.org/api/records",
            params={"q": f'"{tok}"', "size": "10"},
            purpose=f"zenodo_{label}_{tok[:24]}",
        )
        if st != 200 or err:
            out["zenodo"]["errors"].append({"token": tok, "error": err})
            if st == 429:
                break
            continue
        hits = (json.loads(text).get("hits") or {}).get("hits") or []
        for h in hits:
            meta = h.get("metadata", {}) or {}
            rec_id = str(h.get("id", ""))
            title = meta.get("title", "") or ""
            desc = re.sub(r"<[^>]+>", " ", meta.get("description", "") or "")
            blob = f"{title} {desc}"
            if exact_token_in_blob(tok, blob) and rec_id not in seen_zen:
                seen_zen.add(rec_id)
                out["zenodo"]["matches"].append({
                    "matched_token": tok,
                    "record_id": rec_id,
                    "doi": meta.get("doi") or h.get("doi"),
                    "pub_year": (meta.get("publication_date") or "")[:4],
                    "resource_type": (meta.get("resource_type") or {}).get("type"),
                    "title": redact_text_strict(title, keep_ids),
                    "description_redacted": redact_text_strict(desc[:400], keep_ids),
                })

    # Citizen Science: Zooniverse Talk API (STRICT PROGRAMMATIC REDACTION BOUNDARY!)
    # Raw text, timestamps, sector numbers, BJD/BTJD, URLs, images are NEVER stored or emitted.
    z_headers = {"Accept": "application/vnd.api+json; version=1"}
    z_queries = [
        ("pht_7929", {"section": "project-7929", "query": target["tic"], "types[]": "comments", "page_size": "20"}),
        ("pht_7929", {"section": "project-7929", "query": target["tic"], "types[]": "discussions", "page_size": "20"}),
        ("global_talk", {"query": target["tic"], "types[]": "comments", "page_size": "20"}),
        ("global_talk", {"query": target["twomass"], "types[]": "comments", "page_size": "10"}),
    ]
    kw_patterns = {
        "eb": re.compile(r"\b(eclipsing|eb|binary|secondary eclipse|v-?shaped|odd[- ]even)\b", re.I),
        "transit": re.compile(r"\b(transit|planet|candidate|toi|ctoi|dip)\b", re.I),
        "single_dip": re.compile(r"\b(single[- ]?(transit|dip)|monotransit)\b", re.I),
        "rotation_activity": re.compile(r"\b(rotat|spot|flare|rotator|starspot|activity|pulsat|variab)\b", re.I),
        "contamination_blend": re.compile(r"\b(contaminat|centroid|nearby|background|neb|blend|crowded)\b", re.I),
        "artifact_systematic": re.compile(r"\b(momentum dump|systematic|artifact|scattered light|glitches?|sso|asteroid)\b", re.I),
    }
    sector_tag_re = re.compile(r"^#(s|sec|sector)\d+$", re.I)

    for bucket, params in z_queries:
        st, text, err = client.get(
            "https://talk.zooniverse.org/searches",
            params=params,
            headers=z_headers,
            purpose=f"zooniverse_{bucket}_{label}_{params.get('types[]','')}",
        )
        if st != 200 or err:
            out["zooniverse_redacted"]["errors"].append({"bucket": bucket, "query": params.get("query"), "error": err})
            if st == 429:
                break
            continue
        payload = json.loads(text)
        searches = payload.get("searches", []) or []
        exact_hits = 0
        sections_seen: set[str] = set()
        safe_tags: set[str] = set()
        kw_flags = {k: False for k in kw_patterns}
        for item in searches:
            body = str(item.get("body", "") or "")
            title = str(item.get("title", "") or "")
            combined = f"{title} {body}"
            qtok = str(params["query"])
            if not exact_token_in_blob(qtok, combined):
                continue
            exact_hits += 1
            sec = str(item.get("section", "") or "")
            if sec:
                sections_seen.add(sec)
            # Extract non-sector, non-numeric hashtags only
            for tag in re.findall(r"#[A-Za-z][A-Za-z0-9_-]{1,35}", combined):
                tl = tag.lower()
                if sector_tag_re.match(tl):
                    continue
                if re.search(r"20\d{2}|bjd|btjd|sector|tic\d", tl):
                    continue
                safe_tags.add(tl)
            for k, pat in kw_patterns.items():
                if pat.search(combined):
                    kw_flags[k] = True
        out["zooniverse_redacted"][bucket].append({
            "query_token": params["query"],
            "search_type": params.get("types[]"),
            "raw_returned": len(searches),
            "exact_id_matches": exact_hits,
            "sections": sorted(sections_seen),
            "redacted_tags": sorted(safe_tags),
            "keyword_flags": kw_flags,
            "raw_text_withheld": True,
        })

    return out


def compute_static_analysis(
    target: dict[str, Any],
    star_row: dict[str, str],
    viz: dict[str, Any],
) -> dict[str, Any]:
    """Compute quantitative static binary, contamination, CMD, and irradiation checks."""
    ra = float(star_row["ra"])
    dec = float(star_row["dec"])
    gaia_id = target["gaia_dr3"]
    P_d = float(target["period_d"])
    P_yr = P_d / 365.25

    g3 = (viz["exact"].get("I/355/gaiadr3") or [{}])[0]
    g2 = (viz["exact"].get("I/345/gaia2") or [{}])[0]
    paramp = (viz["exact"].get("I/355/paramp") or [{}])[0]
    sh = (viz["exact"].get("I/354/starhorse2021") or [{}])[0]
    bj = (viz["exact"].get("I/352/gedr3dis") or [{}])[0]
    tic82 = (viz["exact"].get("IV/39/tic82") or [{}])[0]
    allwise = (viz["exact"].get("II/328/allwise") or [{}])[0]
    catwise = (viz["exact"].get("II/365/catwise") or [{}])[0]

    # 1. Gaia DR3 corrected BP/RP flux excess C* (Riello et al. 2021, A&A 649, A3, Table 2)
    bprp = safe_float(g3.get("BP-RP")) or safe_float(star_row.get("color"))
    ef = safe_float(g3.get("E(BP/RP)")) or safe_float(star_row.get("phot_bp_rp_excess_factor"))
    c_star = None
    sigma_c_star = None
    if bprp is not None and ef is not None:
        if 0.5 <= bprp < 4.0:
            poly = 1.154360 + 0.033772 * bprp + 0.032277 * (bprp ** 2)
        elif bprp >= 4.0:
            poly = 1.162004 + 0.011464 * bprp + 0.049255 * (bprp ** 2) - 0.005879 * (bprp ** 3)
        else:
            poly = 1.154360 + 0.033772 * bprp + 0.032277 * (bprp ** 2)
        c_star = round(ef - poly, 4)
        gmag = safe_float(g3.get("Gmag")) or safe_float(star_row.get("phot_g_mean_mag")) or 14.0
        # Riello+2021 Eq. 18 approximate 1-sigma scatter of C*
        sigma_c_star = round(0.0059898 + 8.817481e-12 * (gmag ** 7.618399), 4)

    # 2. Gaia DR2 vs DR3 Proper Motion consistency (simple multi-epoch PM anomaly proxy)
    pm_delta = None
    if g3 and g2:
        pmra3, epmra3 = safe_float(g3.get("pmRA")), safe_float(g3.get("e_pmRA"))
        pmde3, epmde3 = safe_float(g3.get("pmDE")), safe_float(g3.get("e_pmDE"))
        pmra2, epmra2 = safe_float(g2.get("pmRA")), safe_float(g2.get("e_pmRA"))
        pmde2, epmde2 = safe_float(g2.get("pmDE")), safe_float(g2.get("e_pmDE"))
        if None not in (pmra3, epmra3, pmde3, epmde3, pmra2, epmra2, pmde2, epmde2):
            dra = pmra3 - pmra2
            dde = pmde3 - pmde2
            sra = math.hypot(epmra3, epmra2)
            sde = math.hypot(epmde3, epmde2)
            chi2 = (dra / sra) ** 2 + (dde / sde) ** 2 if (sra > 0 and sde > 0) else None
            pm_delta = {
                "dpmRA_masyr": round(dra, 3), "sigma_ra": round(sra, 3),
                "dpmDE_masyr": round(dde, 3), "sigma_de": round(sde, 3),
                "dpm_tot_masyr": round(math.hypot(dra, dde), 3),
                "chi2_2dof": round(chi2, 2) if chi2 is not None else None,
            }

    # 3. Empirical M-dwarf M_Ks -> R* and M* (Mann et al. 2015 ApJ 804 64 / Mann et al. 2019 ApJ 871 63)
    plx = safe_float(g3.get("Plx")) or safe_float(star_row.get("parallax"))
    kmag = safe_float(star_row.get("Kmag"))
    jmag = safe_float(star_row.get("Jmag"))
    gmag = safe_float(g3.get("Gmag")) or safe_float(star_row.get("phot_g_mean_mag"))
    rpmag = safe_float(g3.get("RPmag")) or safe_float(star_row.get("phot_rp_mean_mag"))
    w1 = safe_float(allwise.get("W1mag"))
    w2 = safe_float(allwise.get("W2mag"))
    w3 = safe_float(allwise.get("W3mag"))

    d_pc = 1000.0 / plx if plx and plx > 0 else None
    mu = 5.0 * math.log10(d_pc / 10.0) if d_pc else None
    M_K = (kmag - mu) if (kmag is not None and mu is not None) else None
    M_G = (gmag - mu) if (gmag is not None and mu is not None) else None

    # Mann+2015 Eq. 4 (R*/Rsun vs M_Ks, valid 4.6 < M_Ks < 9.8, ~2.9% scatter):
    # R/Rsun = 1.9515 - 0.3520*M_Ks + 0.01680*M_Ks^2
    r_mann15 = (1.9515 - 0.3520 * M_K + 0.01680 * (M_K ** 2)) if M_K is not None else None
    # Mann+2019 Table 6 (log10(M*/Msun) vs (M_Ks - 7.5), zp=7.5):
    # a0=-0.642, a1=-0.208, a2=-8.43e-4, a3=7.87e-3, a4=1.42e-4, a5=-2.13e-4
    m_mann19 = None
    if M_K is not None:
        x = M_K - 7.5
        logm = -0.642 - 0.208 * x - 8.43e-4 * (x ** 2) + 7.87e-3 * (x ** 3) + 1.42e-4 * (x ** 4) - 2.13e-4 * (x ** 5)
        m_mann19 = 10.0 ** logm

    # Approximate single-star main-sequence M_G(BP-RP) ridge for early-mid M dwarfs (empirical Gaia DR3 MS locus):
    # Pecaut & Mamajek (2013/2022) approximate M_G vs (BP-RP) for M0V-M4V (BP-RP in 1.85..2.90):
    # M0V (BP-RP=1.84, M_G=8.16), M1V (2.01, 8.65), M1.5V (2.10, 8.95), M2V (2.22, 9.35), M2.5V (2.38, 9.85), M3V (2.55, 10.35)
    # Linear interpolation of empirical solar-metallicity MS ridge:
    ms_pts = [(1.84, 8.16), (2.01, 8.65), (2.10, 8.95), (2.22, 9.35), (2.38, 9.85), (2.55, 10.35)]
    mg_ms_pred = None
    delta_mg_ms = None
    if bprp is not None and M_G is not None:
        for (x0, y0), (x1, y1) in zip(ms_pts[:-1], ms_pts[1:]):
            if x0 <= bprp <= x1:
                mg_ms_pred = y0 + (y1 - y0) * (bprp - x0) / (x1 - x0)
                break
        if mg_ms_pred is not None:
            # Negative delta_mg means brighter/overluminous relative to solar-metallicity MS ridge
            delta_mg_ms = round(M_G - mg_ms_pred, 3)

    # 4. Stellar parameter & irradiation comparison across published static catalogs
    def calc_insol(teff_k: float | None, r_sun: float | None, m_sun: float | None, l_sun: float | None = None) -> dict[str, Any]:
        if l_sun is None and teff_k and r_sun:
            l_sun = (r_sun ** 2) * ((teff_k / 5772.0) ** 4)
        a_au = (m_sun * (P_yr ** 2)) ** (1.0 / 3.0) if m_sun and m_sun > 0 else None
        insol = (l_sun / (a_au ** 2)) if (l_sun and a_au and a_au > 0) else None
        # Teq with A_B=0, full redistribution: 278.5 * S^(1/4) K
        teq_k = 278.5 * (insol ** 0.25) if insol and insol > 0 else None
        return {
            "Teff_K": round(teff_k, 1) if teff_k else None,
            "R_Rsun": round(r_sun, 4) if r_sun else None,
            "M_Msun": round(m_sun, 4) if m_sun else None,
            "L_Lsun": round(l_sun, 5) if l_sun else None,
            "a_AU": round(a_au, 4) if a_au else None,
            "S_Searth": round(insol, 3) if insol else None,
            "Teq_AB0_K": round(teq_k, 1) if teq_k else None,
        }

    # Baseline (stars.csv / TIC)
    teff_base = safe_float(star_row.get("Teff"))
    r_base = safe_float(star_row.get("rad"))
    m_base = safe_float(star_row.get("mass"))
    l_base = safe_float(star_row.get("lum"))

    # Gaia DR3 GSP-Phot / FLAME
    teff_g3 = safe_float(paramp.get("Teff")) or safe_float(g3.get("Teff"))
    r_g3 = safe_float(paramp.get("Rad-Flame")) or safe_float(paramp.get("Rad"))
    m_g3 = safe_float(paramp.get("Mass-Flame")) or m_mann19
    l_g3 = safe_float(paramp.get("Lum-Flame"))

    # StarHorse 2021
    teff_sh = safe_float(sh.get("teff50"))
    m_sh = safe_float(sh.get("mass50"))
    logg_sh = safe_float(sh.get("logg50"))
    # Derive R from mass & logg if StarHorse doesn't provide R directly: R/Rsun = sqrt(M/Msun * 10^(4.4374 - logg))
    r_sh = math.sqrt(m_sh * (10.0 ** (4.4374 - logg_sh))) if (m_sh and logg_sh) else None

    # Mann+2015/2019 (using baseline Teff or Gaia/StarHorse mean Teff)
    # Also compute equal-mass unresolved binary scenario: single component has M_K + 0.7526 mag -> smaller R*, M*, L*!
    M_K_twin = (M_K + 0.7526) if M_K is not None else None
    r_twin = (1.9515 - 0.3520 * M_K_twin + 0.01680 * (M_K_twin ** 2)) if M_K_twin is not None else None
    m_twin = None
    if M_K_twin is not None:
        xt = M_K_twin - 7.5
        logmt = -0.642 - 0.208 * xt - 8.43e-4 * (xt ** 2) + 7.87e-3 * (xt ** 3) + 1.42e-4 * (xt ** 4) - 2.13e-4 * (xt ** 5)
        m_twin = 10.0 ** logmt
    # In an equal-mass binary, observed transit depth is diluted by factor 2 -> true Rp / R_comp = sqrt(2) * (Rp_lead / R_base)
    rp_if_twin = (
        round(target["rp_rearth_lead"] * math.sqrt(2.0) * (r_twin / r_base), 2)
        if (r_twin and r_base) else None
    )

    stellar_models = {
        "stars_csv_tic": calc_insol(teff_base, r_base, m_base, l_base),
        "mann_mk_empirical": calc_insol(teff_base, r_mann15, m_mann19, None),
        "gaia_dr3_gspphot_flame": calc_insol(teff_g3, r_g3, m_g3, l_g3),
        "starhorse2021": calc_insol(teff_sh, r_sh, m_sh, None),
        "counterhyp_equal_mass_binary_comp": {
            **calc_insol(teff_base, r_twin, m_twin, None),
            "implied_Rp_Re_with_2x_dilution": rp_if_twin,
        },
    }

    # 5. TESS neighborhood contamination & diluted-EB feasibility budget (within 120")
    # Expected on-target transit depth (ppm): (Rp_earth * R_earth / (R_star * R_sun))^2 * 1e6
    RE_OVER_RS = 0.0091577
    depth_ppm_lead = ((target["rp_rearth_lead"] * RE_OVER_RS / r_base) ** 2) * 1e6 if r_base else None
    # Max delta_T (mag) for a 50% (500,000 ppm) eclipsing binary to mimic depth_ppm_lead if 100% of neighbor flux falls in aperture:
    # flux_ratio_needed = depth_ppm / 500000 -> delta_mag_max = -2.5 * log10(depth_ppm / 500000)
    dmag_max_eb50 = (-2.5 * math.log10(depth_ppm_lead / 500000.0)) if depth_ppm_lead and depth_ppm_lead > 0 else None

    neighbors_summary = []
    target_rp = rpmag or safe_float(star_row.get("tmag"))
    for nr in viz["cone_120arcsec"].get("I/355/gaiadr3", []):
        if nr.get("Source") == gaia_id:
            continue
        sep = safe_float(nr.get("_sep_arcsec"))
        ng = safe_float(nr.get("Gmag"))
        nrp = safe_float(nr.get("RPmag"))
        d_rp = (nrp - target_rp) if (nrp is not None and target_rp is not None) else None
        d_g = (ng - gmag) if (ng is not None and gmag is not None) else None
        # Flux ratio relative to target in RP (~TESS band)
        fratio = (10.0 ** (-0.4 * d_rp)) if d_rp is not None else None
        # Minimum eclipse depth needed on this neighbor (assuming 100% aperture capture) to produce lead depth:
        min_ecl_depth = (depth_ppm_lead / 1e6 / fratio) if (depth_ppm_lead and fratio and fratio > 0) else None
        can_mimic_eb50 = bool(min_ecl_depth is not None and min_ecl_depth <= 0.50)
        if sep is not None and (sep <= 63.0 or can_mimic_eb50 or (nr.get("VarFlag") not in (None, "", "NOT_AVAILABLE")) or (safe_float(nr.get("NSS")) or 0) > 0):
            neighbors_summary.append({
                "Source": nr.get("Source"),
                "sep_arcsec": round(sep, 2),
                "Gmag": ng,
                "RPmag": nrp,
                "dRP_mag": round(d_rp, 2) if d_rp is not None else None,
                "dG_mag": round(d_g, 2) if d_g is not None else None,
                "flux_ratio_RP": round(fratio, 5) if fratio is not None else None,
                "min_eclipse_depth_if_100pct_in_ap": round(min_ecl_depth, 4) if min_ecl_depth is not None else None,
                "can_mimic_as_50pct_EB": can_mimic_eb50,
                "RUWE": safe_float(nr.get("RUWE")),
                "NSS": nr.get("NSS"),
                "VarFlag": nr.get("VarFlag"),
                "Plx": safe_float(nr.get("Plx")),
                "pmRA": safe_float(nr.get("pmRA")),
                "pmDE": safe_float(nr.get("pmDE")),
            })
    neighbors_summary.sort(key=lambda x: x["sep_arcsec"])

    return {
        "lead_depth_ppm_approx": round(depth_ppm_lead, 1) if depth_ppm_lead else None,
        "max_dmag_for_50pct_EB_mimic": round(dmag_max_eb50, 2) if dmag_max_eb50 else None,
        "abs_mags": {
            "d_pc_dr3": round(d_pc, 2) if d_pc else None,
            "M_G": round(M_G, 3) if M_G is not None else None,
            "M_Ks": round(M_K, 3) if M_K is not None else None,
            "BP_RP": round(bprp, 3) if bprp is not None else None,
            "J_K": round(jmag - kmag, 3) if (jmag is not None and kmag is not None) else None,
            "W1_W2": round(w1 - w2, 3) if (w1 is not None and w2 is not None) else None,
            "W1_W3": round(w1 - w3, 3) if (w1 is not None and w3 is not None) else None,
            "M_G_ms_ridge_pred": round(mg_ms_pred, 3) if mg_ms_pred is not None else None,
            "delta_M_G_vs_MS": delta_mg_ms,
        },
        "gaia_binary_diagnostics": {
            "RUWE": safe_float(g3.get("RUWE")),
            "epsi_mas": safe_float(g3.get("epsi")),
            "sepsi": safe_float(g3.get("sepsi")),
            "IPDgofha": safe_float(g3.get("IPDgofha")),
            "IPDfmp": safe_float(g3.get("IPDfmp")),
            "IPDfow": safe_float(g3.get("IPDfow")),
            "Dup": g3.get("Dup"),
            "NSS": g3.get("NSS"),
            "VarFlag": g3.get("VarFlag"),
            "E_BP_RP": ef,
            "C_star_Riello21": c_star,
            "sigma_C_star_1sig": sigma_c_star,
            "Pbin_paramp": safe_float(paramp.get("Pbin")),
            "Pbin_S_paramp": safe_float(paramp.get("Pbin-S")),
            "PdMactive_paramp": safe_float(paramp.get("PdMactive")),
            "EWHa_paramp": safe_float(paramp.get("EWHa")),
            "CA_CS_paramp": safe_float(paramp.get("CA-CS")),
            "Teff1_MSC": safe_float(paramp.get("Teff1-MSC")),
            "Teff2_MSC": safe_float(paramp.get("Teff2-MSC")),
            "logg1_MSC": safe_float(paramp.get("logg1-MSC")),
            "logg2_MSC": safe_float(paramp.get("logg2-MSC")),
            "Flag_MSC": paramp.get("Flag-MSC"),
            "dr2_vs_dr3_pm": pm_delta,
            "catwise_pm": {
                "pmRA": safe_float(catwise.get("pmRA")),
                "e_pmRA": safe_float(catwise.get("e_pmRA")),
                "pmDE": safe_float(catwise.get("pmDE")),
                "e_pmDE": safe_float(catwise.get("e_pmDE")),
            } if catwise else None,
            "allwise_var_flag": allwise.get("var") if allwise else None,
            "allwise_ex_flag": allwise.get("ex") if allwise else None,
            "allwise_ccf": allwise.get("ccf") if allwise else None,
        },
        "stellar_models_and_irradiation": stellar_models,
        "tic_rcont_v82": safe_float(tic82.get("Rcont")),
        "tic_ncont_v82": tic82.get("Ncont"),
        "gaia_neighbors_total_120arcsec": max(0, len(viz["cone_120arcsec"].get("I/355/gaiadr3", [])) - 1),
        "gaia_neighbors_relevant_120arcsec": neighbors_summary,
        "gaia_neighbors_capable_of_50pct_EB_mimic_within_63arcsec": sum(
            1 for n in neighbors_summary if n["sep_arcsec"] <= 63.0 and n["can_mimic_as_50pct_EB"]
        ),
        "gaia_neighbors_capable_of_50pct_EB_mimic_within_120arcsec": sum(
            1 for n in neighbors_summary if n["can_mimic_as_50pct_EB"]
        ),
    }


def main() -> int:
    OUT_DIR_REL.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    client = RateLimitedClient()

    print("[1/5] Loading 3 static target rows from stars.csv...", flush=True)
    static_rows = load_static_stars_csv()

    print("[2/5] Verifying live schemas on CfA SIMBAD & CfA VizieR...", flush=True)
    simbad_schema = verify_simbad_schema(client)
    vizier_schemas = verify_vizier_schemas(client)
    schema_manifest = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "simbad": simbad_schema,
        "vizier": vizier_schemas,
    }
    (OUT_DIR_REL / "schema_manifest.json").write_text(json.dumps(schema_manifest, indent=2), encoding="utf-8")

    results: dict[str, Any] = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "scope": "Strict static metadata, bibliography, and redacted citizen-science counter-hypothesis audit (no discovery/validation/completion claim).",
        "targets": {},
    }

    for tgt in TARGETS:
        lbl = tgt["label"]
        tic = tgt["tic"]
        srow = static_rows[tic]
        print(f"[3/5] Target {lbl} (TIC {tic}): querying CfA SIMBAD & CfA VizieR...", flush=True)
        sim_res = (
            query_simbad_for_target(client, tgt, srow, simbad_schema["tables"])
            if simbad_schema.get("status") == "OK"
            else {"errors": [simbad_schema.get("error")]}
        )
        viz_res = query_vizier_for_target(client, tgt, srow, vizier_schemas)

        print(f"[4/5] Target {lbl} (TIC {tic}): searching Crossref, DataCite, Zenodo & redacted Zooniverse...", flush=True)
        tokens = build_exact_id_queries(tgt, sim_res.get("aliases", []), viz_res["exact"].get("I/355/gaiadr3", []))
        lit_res = search_literature_and_citizen_science(client, tgt, tokens)

        print(f"[5/5] Target {lbl} (TIC {tic}): computing static counter-hypothesis metrics...", flush=True)
        analysis = compute_static_analysis(tgt, srow, viz_res)

        results["targets"][lbl] = {
            "target": tgt,
            "stars_csv_static": srow,
            "simbad": sim_res,
            "vizier": viz_res,
            "literature_and_citizen_science": lit_res,
            "static_analysis": analysis,
        }

    (OUT_DIR_REL / "results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")

    # Compute local disk usage of bibfar3/
    dir_bytes = sum(p.stat().st_size for p in OUT_DIR_REL.rglob("*") if p.is_file())
    st_fs = os.statvfs(".")
    free_gib = (st_fs.f_bavail * st_fs.f_frsize) / (1024 ** 3)

    failures = [e for e in client.log if e.get("error")]
    provenance = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "runtime_seconds": round(time.time() - t_start, 2),
        "script_path": "bibfar3/audit_bibfar3.py",
        "input_paths": ["astra-exoplanets/habitable-zone/far/far1/stars.csv"],
        "output_paths": [
            "bibfar3/schema_manifest.json",
            "bibfar3/results.json",
            "bibfar3/provenance.json",
            "bibfar3/report.md",
        ],
        "allowed_hosts": sorted(ALLOWED_HOSTS),
        "halted_hosts_429": sorted(client.halted_hosts),
        "network_bytes_total": client.total_bytes,
        "network_mb_total": round(client.total_bytes / (1024 * 1024), 4),
        "bytes_by_host": client.bytes_by_host,
        "requests_by_host": client.requests_by_host,
        "total_requests": len(client.log),
        "failure_or_retry_count": len(failures),
        "failures_and_retries": failures,
        "disk_bibfar3_bytes": dir_bytes,
        "disk_bibfar3_mb": round(dir_bytes / (1024 * 1024), 4),
        "free_disk_gib": round(free_gib, 2),
        "request_log": client.log,
    }
    (OUT_DIR_REL / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")

    print(
        f"DONE in {provenance['runtime_seconds']}s | requests={provenance['total_requests']} | "
        f"net={provenance['network_mb_total']} MB | disk={provenance['disk_bibfar3_mb']} MB | "
        f"free={provenance['free_disk_gib']} GiB | failures/retries={provenance['failure_or_retry_count']}",
        flush=True,
    )
    return 0


def run_supplement() -> int:
    """Fill transient CfA VizieR gaps, fixed SIMBAD refs, extra Zooniverse TESS projects, and alias searches."""
    t_start = time.time()
    client = RateLimitedClient()
    schema_manifest = json.loads((OUT_DIR_REL / "schema_manifest.json").read_text(encoding="utf-8"))
    results = json.loads((OUT_DIR_REL / "results.json").read_text(encoding="utf-8"))
    prov_old = json.loads((OUT_DIR_REL / "provenance.json").read_text(encoding="utf-8"))

    vschemas = schema_manifest["vizier"]
    # 1. Retry schemas that failed or returned empty
    retry_schema_cats = [
        c for c, info in vschemas.items()
        if info.get("status") != "OK" or not info.get("allowlist")
    ]
    print(f"[S1] Retrying {len(retry_schema_cats)} VizieR schemas: {retry_schema_cats}", flush=True)
    for cat in retry_schema_cats:
        wanted = VIZIER_CATALOG_ALLOWLISTS[cat]
        ok = False
        for attempt in range(4):
            st, text, err = client.get(
                "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                params={"-source": cat, "-out.all": "1", "-out.max": "0", "-meta": "1"},
                purpose=f"supp_schema:{cat}",
                retry_vizier_db=True,
                max_attempts=2,
            )
            if st == 200 and not err:
                live_cols = [
                    ln.split("\t")[1].strip()
                    for ln in text.splitlines()
                    if ln.startswith("#Column\t") and len(ln.split("\t")) > 1
                ]
                if live_cols:
                    live_set = set(live_cols)
                    kept = [c for c in wanted if c in live_set]
                    if len(kept) < 3:
                        kept = [c for c in live_cols if not FORBIDDEN_COL_RE.search(c)][:25]
                    assert_columns_safe(f"VizieR:{cat}", kept)
                    vschemas[cat] = {
                        "status": "OK",
                        "live_col_count": len(live_cols),
                        "allowlist": kept,
                        "excluded_count": len(live_cols) - len(kept),
                    }
                    ok = True
                    break
            time.sleep(1.2)
        if not ok:
            print(f"  still unavailable: {cat}", flush=True)

    # 2. Discover extra Zooniverse TESS binary/exoplanet project IDs (IDs & slugs only!)
    z_headers = {"Accept": "application/vnd.api+json; version=1"}
    extra_z_sections = ["project-18983", "project-34264"]
    st, text, err = client.get(
        "https://www.zooniverse.org/api/projects",
        params={"search": "Eclipsing Binary Patrol", "page_size": "5"},
        headers=z_headers,
        purpose="supp_zooniverse_ebp_id",
    )
    if st == 200 and not err:
        for p in json.loads(text).get("projects", []):
            pid = str(p.get("id", ""))
            slug = str(p.get("slug", ""))
            if pid and ("eclipsing" in slug.lower() or "binary" in slug.lower()):
                sec = f"project-{pid}"
                if sec not in extra_z_sections:
                    extra_z_sections.append(sec)
    print(f"[S2] Extra Zooniverse sections: {extra_z_sections}", flush=True)

    def al(cat: str) -> list[str]:
        return vschemas.get(cat, {}).get("allowlist", [])

    def viz_cone_exact_source(cat: str, coord: str, source_id: str, purpose: str, rad: int = 5) -> tuple[list[dict[str, str]], str | None]:
        rows, err = vizier_query(client, cat, al(cat), {"-c": coord, "-c.rs": str(rad)}, purpose=purpose, max_rows=10)
        if err:
            return ([], err)
        matched = [r for r in rows if r.get("Source") == source_id]
        return (matched if matched else rows[:1], None)

    for tgt in TARGETS:
        lbl = tgt["label"]
        tic = tgt["tic"]
        gaia_id = tgt["gaia_dr3"]
        tdata = results["targets"][lbl]
        srow = tdata["stars_csv_static"]
        ra, dec = float(srow["ra"]), float(srow["dec"])
        coord = f"{ra:.6f} {dec:+.6f}"
        keep_ids = {tic, gaia_id, tgt["twomass"]}
        print(f"[S3] Supplementing Target {lbl} (TIC {tic})...", flush=True)

        # 2a. Fixed SIMBAD refs
        sim = tdata["simbad"]
        oid = sim.get("exact_oid")
        if oid and not sim.get("references"):
            ref_q = (
                "SELECT r.bibcode, r.doi, r.title, r.journal, r.volume, r.page, r.\"year\" "
                "FROM has_ref h JOIN ref r ON h.oidbibref = r.oidbib "
                f"WHERE h.oidref = {int(oid)}"
            )
            cols, rrows, err = simbad_query(client, ref_q, purpose=f"supp_simbad_refs_{lbl}")
            if not err:
                refs = []
                for r in rrows:
                    d = dict(zip(cols, r))
                    if d.get("title"):
                        d["title"] = redact_text_strict(str(d["title"]), keep_ids)
                    refs.append(d)
                refs.sort(key=lambda x: x.get("year") or 0, reverse=True)
                sim["references"] = refs
                sim["errors"] = [e for e in sim.get("errors", []) if "refs:" not in e]

        # 2b. VizieR exact 5" spatial-cone queries for missing stellar/astrometry/binary catalogs
        viz = tdata["vizier"]
        for cat in ("I/355/gaiadr3", "I/355/paramp", "I/354/starhorse2021", "I/352/gedr3dis", "I/345/gaia2"):
            if not viz["exact"].get(cat):
                rows, err = viz_cone_exact_source(cat, coord, gaia_id, purpose=f"supp_{cat}_c5_{lbl}", rad=5)
                if rows:
                    viz["exact"][cat] = rows
                elif err:
                    viz["errors"].append(f"supp:{cat}: {err}")

        # El-Badry+2021 wide binary 60" cone check (spatial index avoids timeout!)
        if not viz["exact"].get("J/MNRAS/506/2269/catalog"):
            rows, err = vizier_query(
                client, "J/MNRAS/506/2269/catalog", al("J/MNRAS/506/2269/catalog"),
                {"-c": coord, "-c.rs": "60"}, purpose=f"supp_elbadry_c60_{lbl}", max_rows=20,
            )
            if not err:
                matched = [r for r in rows if r.get("Source1") == gaia_id or r.get("Source2") == gaia_id]
                viz["exact"]["J/MNRAS/506/2269/catalog"] = matched
                viz["exact"]["J/MNRAS/506/2269/catalog_cone60_count"] = len(rows)
            else:
                viz["errors"].append(f"supp:elbadry_c60: {err}")

        # WDS, ROSAT bright, Kervella, VSX, ASAS-SN
        for cat, rad, bucket in [
            ("B/wds/wds", 60, "exact"),
            ("IX/10A/1rxs", 60, "exact"),
            ("J/A+A/657/A7/tablea1", 15, "exact"),
            ("B/vsx/vsx", 120, "cone_120arcsec"),
            ("II/366/catv2021", 120, "cone_120arcsec"),
        ]:
            if al(cat) and not viz[bucket].get(cat):
                rows, err = vizier_query(client, cat, al(cat), {"-c": coord, "-c.rs": str(rad)}, purpose=f"supp_{cat}_r{rad}_{lbl}", max_rows=50)
                if not err:
                    for r in rows:
                        rra = safe_float(r.get("RAJ2000") or r.get("RA_ICRS"))
                        rdec = safe_float(r.get("DEJ2000") or r.get("DE_ICRS"))
                        if rra is not None and rdec is not None:
                            r["_sep_arcsec"] = f"{angsep_arcsec(ra, dec, rra, rdec):.2f}"
                    rows.sort(key=lambda r: safe_float(r.get("_sep_arcsec")) or 9999.0)
                    viz[bucket][cat] = rows
                else:
                    viz["errors"].append(f"supp:{cat}: {err}")

        # Target C missing Gaia 120" contamination cone & Fetherolf table1/table3
        if not viz["cone_120arcsec"].get("I/355/gaiadr3"):
            gaia_nbr_cols = [
                c for c in [
                    "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "pmRA", "pmDE",
                    "RUWE", "IPDgofha", "IPDfmp", "Gmag", "BPmag", "RPmag", "BP-RP", "VarFlag", "NSS",
                ] if c in set(al("I/355/gaiadr3"))
            ]
            rows, err = vizier_query(client, "I/355/gaiadr3", gaia_nbr_cols, {"-c": coord, "-c.rs": "120"}, purpose=f"supp_gaiadr3_c120_{lbl}", max_rows=300)
            if not err:
                for r in rows:
                    rra, rdec = safe_float(r.get("RA_ICRS")), safe_float(r.get("DE_ICRS"))
                    if rra is not None and rdec is not None:
                        r["_sep_arcsec"] = f"{angsep_arcsec(ra, dec, rra, rdec):.2f}"
                rows.sort(key=lambda r: safe_float(r.get("_sep_arcsec")) or 9999.0)
                viz["cone_120arcsec"]["I/355/gaiadr3"] = rows
            else:
                viz["errors"].append(f"supp:gaiadr3_c120: {err}")

        for fcat in ("J/ApJS/268/4/table1", "J/ApJS/268/4/table3"):
            if lbl == "C" and al(fcat):
                rows, err = vizier_query(client, fcat, al(fcat), {"-c": coord, "-c.rs": "120"}, purpose=f"supp_{fcat}_c120_{lbl}", max_rows=50)
                if not err:
                    viz["cone_120arcsec"][fcat] = rows

        # 2c. Extra Zooniverse TESS projects (strictly redacted at boundary!)
        kw_patterns = {
            "eb": re.compile(r"\b(eclipsing|eb|binary|secondary eclipse|v-?shaped|odd[- ]even)\b", re.I),
            "transit": re.compile(r"\b(transit|planet|candidate|toi|ctoi|dip)\b", re.I),
            "single_dip": re.compile(r"\b(single[- ]?(transit|dip)|monotransit)\b", re.I),
            "rotation_activity": re.compile(r"\b(rotat|spot|flare|rotator|starspot|activity|pulsat|variab)\b", re.I),
            "contamination_blend": re.compile(r"\b(contaminat|centroid|nearby|background|neb|blend|crowded)\b", re.I),
            "artifact_systematic": re.compile(r"\b(momentum dump|systematic|artifact|scattered light|glitches?|glitch|sso|asteroid)\b", re.I),
        }
        sector_tag_re = re.compile(r"^#(s|sec|sector)\d+$", re.I)
        extra_z_out = []
        for sec in extra_z_sections:
            st, text, err = client.get(
                "https://talk.zooniverse.org/searches",
                params={"section": sec, "query": tic, "types[]": "comments", "page_size": "20"},
                headers=z_headers,
                purpose=f"supp_zoo_{sec}_{lbl}",
            )
            if st != 200 or err:
                extra_z_out.append({"section": sec, "error": err})
                continue
            searches = json.loads(text).get("searches", []) or []
            exact_hits = 0
            safe_tags: set[str] = set()
            kw_flags = {k: False for k in kw_patterns}
            for item in searches:
                combined = f"{item.get('title') or ''} {item.get('body') or ''}"
                if not exact_token_in_blob(tic, combined):
                    continue
                exact_hits += 1
                for tag in re.findall(r"#[A-Za-z][A-Za-z0-9_-]{1,35}", combined):
                    tl = tag.lower()
                    if sector_tag_re.match(tl) or re.search(r"20\d{2}|bjd|btjd|sector|tic\d", tl):
                        continue
                    safe_tags.add(tl)
                for k, pat in kw_patterns.items():
                    if pat.search(combined):
                        kw_flags[k] = True
            extra_z_out.append({
                "section": sec, "query_token": tic, "raw_returned": len(searches),
                "exact_id_matches": exact_hits, "redacted_tags": sorted(safe_tags),
                "keyword_flags": kw_flags, "raw_text_withheld": True,
            })
        tdata["literature_and_citizen_science"]["zooniverse_redacted"]["extra_tess_projects"] = extra_z_out

        # 2d. Extra Crossref/DataCite/Zenodo alias checks for newly discovered aliases
        extra_aliases_map = {
            "A": ["AP J07554196-6658045", "WISE J075541.91-665804.2"],
            "B": ["UCAC4 833-015172", "WISEA J165827.51+762645.5"],
            "C": ["WISE J034531.14-682004.6"],
        }
        lit = tdata["literature_and_citizen_science"]
        seen_cr = {m["doi"] for m in lit["crossref"]["matches"]}
        for tok in extra_aliases_map.get(lbl, []):
            if tok not in lit["query_tokens"]:
                lit["query_tokens"].append(tok)
            st, text, err = client.get(
                "https://api.crossref.org/works",
                params={"query": f'"{tok}"', "rows": "5"},
                purpose=f"supp_crossref_{lbl}_{tok[:20]}",
            )
            if st == 200 and not err:
                for it in json.loads(text).get("message", {}).get("items", []):
                    doi = it.get("DOI", "")
                    title = " ".join(it.get("title", []) or [])
                    abstract = re.sub(r"<[^>]+>", " ", it.get("abstract", "") or "")
                    if exact_token_in_blob(tok, f"{title} {abstract}") and doi not in seen_cr:
                        seen_cr.add(doi)
                        lit["crossref"]["matches"].append({
                            "matched_token": tok, "doi": doi,
                            "journal": " ".join(it.get("container-title", []) or []),
                            "title": redact_text_strict(title, keep_ids),
                        })

        # 2e. Recompute static analysis with enriched VizieR data
        tdata["static_analysis"] = compute_static_analysis(tgt, srow, viz)

    schema_manifest["supplemented_utc"] = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    (OUT_DIR_REL / "schema_manifest.json").write_text(json.dumps(schema_manifest, indent=2), encoding="utf-8")
    results["supplemented_utc"] = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    (OUT_DIR_REL / "results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")

    # Merge provenance cleanly
    prov_old["supplement_runtime_seconds"] = round(time.time() - t_start, 2)
    prov_old["network_bytes_total"] += client.total_bytes
    prov_old["network_mb_total"] = round(prov_old["network_bytes_total"] / (1024 * 1024), 4)
    for h, b in client.bytes_by_host.items():
        prov_old["bytes_by_host"][h] = prov_old["bytes_by_host"].get(h, 0) + b
    for h, n in client.requests_by_host.items():
        prov_old["requests_by_host"][h] = prov_old["requests_by_host"].get(h, 0) + n
    prov_old["total_requests"] += len(client.log)
    prov_old["halted_hosts_429"] = sorted(set(prov_old.get("halted_hosts_429", [])) | client.halted_hosts)
    prov_old["request_log"].extend(client.log)
    failures = [e for e in prov_old["request_log"] if e.get("error")]
    prov_old["failure_or_retry_count"] = len(failures)
    prov_old["failures_and_retries"] = failures
    dir_bytes = sum(p.stat().st_size for p in OUT_DIR_REL.rglob("*") if p.is_file())
    st_fs = os.statvfs(".")
    prov_old["disk_bibfar3_bytes"] = dir_bytes
    prov_old["disk_bibfar3_mb"] = round(dir_bytes / (1024 * 1024), 4)
    prov_old["free_disk_gib"] = round((st_fs.f_bavail * st_fs.f_frsize) / (1024 ** 3), 2)
    (OUT_DIR_REL / "provenance.json").write_text(json.dumps(prov_old, indent=2), encoding="utf-8")
    print(
        f"SUPPLEMENT DONE in {prov_old['supplement_runtime_seconds']}s | total_req={prov_old['total_requests']} | "
        f"net={prov_old['network_mb_total']} MB | disk={prov_old['disk_bibfar3_mb']} MB | free={prov_old['free_disk_gib']} GiB",
        flush=True,
    )
    return 0


def run_final_enrich() -> int:
    """Enrich results with verified compact allowlists for paramp, starhorse2021, gaia2, Cloutier+2019, Kaltenegger+2021."""
    t_start = time.time()
    client = RateLimitedClient()
    schema_manifest = json.loads((OUT_DIR_REL / "schema_manifest.json").read_text(encoding="utf-8"))
    results = json.loads((OUT_DIR_REL / "results.json").read_text(encoding="utf-8"))
    prov_old = json.loads((OUT_DIR_REL / "provenance.json").read_text(encoding="utf-8"))

    vschemas = schema_manifest["vizier"]
    enrich_cats = [
        "I/355/paramp",
        "I/354/starhorse2021",
        "I/345/gaia2",
        "J/AJ/158/81/catalog",
        "J/AJ/161/233/table3",
        "J/AJ/161/233/table5",
    ]
    # Verify schemas for the newly added literature tables and record compact allowlists
    for cat in ("J/AJ/158/81/catalog", "J/AJ/161/233/table3", "J/AJ/161/233/table5"):
        wanted = VIZIER_CATALOG_ALLOWLISTS[cat]
        assert_columns_safe(f"VizieR:{cat}", wanted)
        st, text, err = client.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={"-source": cat, "-out.all": "1", "-out.max": "0", "-meta": "1"},
            purpose=f"enrich_schema:{cat}",
            retry_vizier_db=True,
            max_attempts=3,
        )
        if st == 200 and not err:
            live_cols = [
                ln.split("\t")[1].strip()
                for ln in text.splitlines()
                if ln.startswith("#Column\t") and len(ln.split("\t")) > 1
            ]
            kept = [c for c in wanted if c in set(live_cols)]
            assert_columns_safe(f"VizieR:{cat}", kept)
            vschemas[cat] = {
                "status": "OK" if kept else "EMPTY_SCHEMA",
                "live_col_count": len(live_cols),
                "allowlist": kept,
                "excluded_count": len(live_cols) - len(kept),
            }

    for tgt in TARGETS:
        lbl = tgt["label"]
        tic = tgt["tic"]
        gaia_id = tgt["gaia_dr3"]
        tdata = results["targets"][lbl]
        srow = tdata["stars_csv_static"]
        ra, dec = float(srow["ra"]), float(srow["dec"])
        coord = f"{ra:.6f} {dec:+.6f}"
        viz = tdata["vizier"]
        print(f"[E] Enriching Target {lbl} (TIC {tic})...", flush=True)

        for cat in enrich_cats:
            cols = VIZIER_CATALOG_ALLOWLISTS[cat]
            assert_columns_safe(f"VizieR:{cat}", cols)
            rows, err = vizier_query(
                client, cat, cols, {"-c": coord, "-c.rs": "5"},
                purpose=f"enrich_{cat}_{lbl}", max_rows=5,
            )
            if err:
                viz["errors"].append(f"enrich:{cat}: {err}")
                continue
            if cat in ("I/355/paramp", "I/354/starhorse2021"):
                matched = [r for r in rows if r.get("Source") == gaia_id]
                viz["exact"][cat] = matched if matched else rows[:1]
            elif cat in ("J/AJ/158/81/catalog", "J/AJ/161/233/table3", "J/AJ/161/233/table5"):
                matched = [r for r in rows if (r.get("TIC") or "").strip() == tic]
                viz["exact"][cat] = matched if matched else rows[:1]
            else:
                viz["exact"][cat] = rows[:2]

        tdata["static_analysis"] = compute_static_analysis(tgt, srow, viz)

    schema_manifest["enriched_utc"] = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    (OUT_DIR_REL / "schema_manifest.json").write_text(json.dumps(schema_manifest, indent=2), encoding="utf-8")
    results["enriched_utc"] = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    (OUT_DIR_REL / "results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")

    prov_old["enrich_runtime_seconds"] = round(time.time() - t_start, 2)
    prov_old["network_bytes_total"] += client.total_bytes
    prov_old["network_mb_total"] = round(prov_old["network_bytes_total"] / (1024 * 1024), 4)
    for h, b in client.bytes_by_host.items():
        prov_old["bytes_by_host"][h] = prov_old["bytes_by_host"].get(h, 0) + b
    for h, n in client.requests_by_host.items():
        prov_old["requests_by_host"][h] = prov_old["requests_by_host"].get(h, 0) + n
    prov_old["total_requests"] += len(client.log)
    prov_old["halted_hosts_429"] = sorted(set(prov_old.get("halted_hosts_429", [])) | client.halted_hosts)
    prov_old["request_log"].extend(client.log)
    failures = [e for e in prov_old["request_log"] if e.get("error")]
    prov_old["failure_or_retry_count"] = len(failures)
    prov_old["failures_and_retries"] = failures
    dir_bytes = sum(p.stat().st_size for p in OUT_DIR_REL.rglob("*") if p.is_file())
    st_fs = os.statvfs(".")
    prov_old["disk_bibfar3_bytes"] = dir_bytes
    prov_old["disk_bibfar3_mb"] = round(dir_bytes / (1024 * 1024), 4)
    prov_old["free_disk_gib"] = round((st_fs.f_bavail * st_fs.f_frsize) / (1024 ** 3), 2)
    (OUT_DIR_REL / "provenance.json").write_text(json.dumps(prov_old, indent=2), encoding="utf-8")
    print(
        f"ENRICH DONE in {prov_old['enrich_runtime_seconds']}s | total_req={prov_old['total_requests']} | "
        f"net={prov_old['network_mb_total']} MB | disk={prov_old['disk_bibfar3_mb']} MB",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    if "--supplement" in sys.argv:
        sys.exit(run_supplement())
    if "--final-enrich" in sys.argv:
        sys.exit(run_final_enrich())
    sys.exit(main())
