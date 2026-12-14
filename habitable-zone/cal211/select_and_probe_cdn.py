#!/usr/bin/env python3
"""
Step 3: Assemble a curated pool of ~34 highest-quality close-binary controls
spanning sep 0.039-0.62 arcsec (heavily emphasizing 0.08-0.25" & dmag 1-5 & red stars,
plus ultra-close 0.04-0.08" and multi-epoch 0.26-0.62" benchmarks), inspect all
raw VizieR measurements, and perform a lightweight (~150 KB/source) ESA CDN
footer + source_id index probe to compute exact network budgets and verify
EpochImageGoldenSample presence before downloading any CCD windows.
"""
import datetime
import io
import json
import math
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests

OUT_ROOT = Path(__file__).resolve().parent
CAT_DIR = OUT_ROOT / "catalogs"

CDN_BASE = "https://cdn.gea.esac.esa.int"
S3_LIST_BASE = "https://gaia-dr4.eu-1.cdn77-storage.com/"
PRODUCT_PREFIX = "Gaia/gdr4/Golden_sample/EpochImageGoldenSample"


def hp_prefix(source_id: int) -> str:
    return format(int(source_id) >> 59, "X") + "".join(
        str((int(source_id) >> k) & 3) for k in range(57, 34, -2)
    )


class TinyRangeFile(io.RawIOBase):
    def __init__(self, url: str, session: requests.Session):
        self.url = url
        self.sess = session
        h = self.sess.head(url, timeout=20)
        h.raise_for_status()
        self.size = int(h.headers["Content-Length"])
        self.pos = 0
        self.bytes_read = 0

    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos

    def seek(self, offset, whence=0):
        new_pos = offset if whence == 0 else (self.pos + offset if whence == 1 else self.size + offset)
        self.pos = max(0, min(new_pos, self.size))
        return self.pos

    def read(self, n=-1):
        end = self.size if n < 0 else min(self.pos + n, self.size)
        if end <= self.pos:
            return b""
        r = self.sess.get(
            self.url,
            headers={"Range": f"bytes={self.pos}-{end - 1}", "Accept-Encoding": "identity"},
            timeout=(15, 60),
        )
        r.raise_for_status()
        self.bytes_read += len(r.content)
        self.pos = end
        return r.content


def list_region_files(session, hp_addr, region_cache):
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    for depth in (6, 5, 4, 3):
        reg = hp_addr[:depth]
        if reg in region_cache:
            return reg, region_cache[reg]
        prefix = f"{PRODUCT_PREFIX}/data/region={reg}/"
        time.sleep(0.1)
        r = session.get(S3_LIST_BASE, params={"prefix": prefix}, timeout=30)
        r.raise_for_status()
        root = ET.fromstring(r.content)
        entries = []
        for c in root.findall("s3:Contents", ns):
            key = c.find("s3:Key", ns).text
            if key.endswith(".parquet"):
                entries.append(
                    {
                        "key": key,
                        "url": f"{CDN_BASE}/{key}",
                        "size": int(c.find("s3:Size", ns).text),
                    }
                )
        if entries:
            entries.sort(key=lambda x: x["key"])
            region_cache[reg] = entries
            return reg, entries
    return None, []


def locate_and_estimate(session, files, source_id, footer_cache):
    def get_bounds(finfo):
        url = finfo["url"]
        if url not in footer_cache:
            time.sleep(0.1)
            rr = TinyRangeFile(url, session)
            pf = pq.ParquetFile(rr, pre_buffer=False)
            md = pf.metadata
            sid_i = pf.schema.names.index("source_id")
            rg_bounds = []
            for j in range(md.num_row_groups):
                st = md.row_group(j).column(sid_i).statistics
                rg_comp = sum(md.row_group(j).column(c).total_compressed_size for c in range(md.row_group(j).num_columns))
                rg_bounds.append((j, int(st.min), int(st.max), int(md.row_group(j).num_rows), int(rg_comp)))
            footer_cache[url] = {
                "finfo": finfo, "rr": rr, "pf": pf,
                "min": min(b[1] for b in rg_bounds),
                "max": max(b[2] for b in rg_bounds),
                "rg_bounds": rg_bounds,
            }
        return footer_cache[url]

    lo, hi = 0, len(files) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        info = get_bounds(files[mid])
        if source_id < info["min"]:
            hi = mid - 1
        elif source_id > info["max"]:
            lo = mid + 1
        else:
            matches = [b for b in info["rg_bounds"] if b[1] <= source_id <= b[2]]
            if not matches:
                return {"found": False, "reason": "gap_between_rgs"}
            pf = info["pf"]
            est_bytes = 0
            n_rows_found = 0
            rg_details = []
            for rg_idx, rmin, rmax, n_rg_rows, rg_comp in matches:
                sids = pf.read_row_group(rg_idx, columns=["source_id"], use_threads=False).column(0).to_numpy()
                idx = np.flatnonzero(sids == source_id)
                if len(idx) > 0:
                    n_rows_found += int(len(idx))
                    frac = float(idx[-1] + 1) / float(n_rg_rows)
                    # Buffered streaming reads up to max_i + ~2 MB overhead
                    est_rg_bytes = int(rg_comp * min(1.0, frac + 0.03)) + 2_000_000
                    est_bytes += est_rg_bytes
                    rg_details.append({
                        "rg": rg_idx, "n_rows": int(len(idx)),
                        "pos_frac": round(frac, 3), "rg_comp_mb": round(rg_comp / 1e6, 2),
                        "est_fetch_mb": round(est_rg_bytes / 1e6, 2),
                    })
            if n_rows_found == 0:
                return {"found": False, "reason": "not_in_rg_rows", "file": info["finfo"]["key"]}
            return {
                "found": True,
                "file": info["finfo"]["key"],
                "n_transits": n_rows_found,
                "est_fetch_mb": round(est_bytes / 1e6, 2),
                "rg_details": rg_details,
            }
    return {"found": False, "reason": "outside_region_bounds"}


def main():
    raw = pd.read_csv(CAT_DIR / "ground_speckle_ao_raw.csv", low_memory=False)
    cand = pd.read_csv(CAT_DIR / "gdr4_matched_candidates.csv")

    # Curated 34 top candidates across all strata:
    # A. Ultra-close (0.039-0.085")
    # B. Core priority zone (0.08-0.25", Delta-G 1-5, primarily red + top optical speckle)
    # C. Close red M dwarfs (0.08-0.25", Delta-G 0.5-1.0)
    # D. Medium-wide red & multi-epoch benchmarks (0.26-0.62", Delta-G 1-3)
    CURATED_SYS_IDS = [
        # Ultra-close (0.039-0.085")
        657,  # 0.039", dmag 0.91, G=13.80, BP-RP=1.74 (red), Lester21 Gemini 562nm (2019.77)
        494,  # 0.043", dmag 0.36, G=13.78, BP-RP=1.32, Furlan17 DSSI 562/880nm (WDS 2015)
        423,  # 0.059", dmag 0.35, G=14.29, BP-RP=1.63 (red), Furlan17 DSSI 562/880nm (WDS 2014-15)
        # Core priority zone (0.08-0.25", dmag ~1-5) — RED FIRST!
        131,  # 0.106", dmag 1.05, G=13.86, BP-RP=3.29 (M dwarf!), Vrijmoet22 SOAR 2 ep (2019.5-2020.0, slow PA)
        347,  # 0.108", dmag 3.22, G=15.52, BP-RP=2.00 (red!), Colton21+Furlan17+Kraus16 (2014.6-2015.5)
        562,  # 0.120", dmag 2.20, G=13.54, BP-RP=1.61 (red!), Ziegler21 SOAR TESS (2019.86)
        299,  # 0.187", dmag 1.86, G=13.55, BP-RP=2.20 (M dwarf!), Lamman20 Robo-AO i' (2016.82)
        255,  # 0.197", dmag 1.21, G=13.30, BP-RP=2.72 (M dwarf!), Lamman20 Robo-AO i' (2017.23)
        183,  # 0.202", dmag 1.57, G=13.45, BP-RP=2.71 (M dwarf!), Lamman20 Robo-AO i' (2016.79)
        57,   # 0.228", dmag 1.13, G=14.02, BP-RP=3.24 (M dwarf!), Clark24 POKEMON 700nm (2017.27)
        104,  # 0.239", dmag 2.80, G=14.17, BP-RP=3.75 (M dwarf!), Vrijmoet22 SOAR 3 ep (2019.9-2020.8)
        # Core priority zone (0.08-0.25", dmag 1-5) — SOLAR/K-TYPE ULTRA-STATIC BENCHMARKS
        390,  # 0.107", dmag 2.41, G=15.39, BP-RP=0.91, Furlan17 HST F555W/F775W (d=1445pc)
        412,  # 0.164", dmag 2.01, G=13.70, BP-RP=0.87, Furlan17 DSSI 692nm (d=881pc)
        331,  # 0.191", dmag 1.33, G=14.11, BP-RP=1.03, Colton21+Furlan17+Baranec16 3 ep (2011.7-2015.6)
        387,  # 0.196", dmag 3.45, G=13.82, BP-RP=1.03, Furlan17 DSSI 692nm (d=1154pc)
        633,  # 0.201", dmag 1.96, G=14.06, BP-RP=1.01, Lester21 Gemini 832nm (2020.04, d=791pc)
        519,  # 0.237", dmag 1.80, G=13.18, BP-RP=0.82, Ziegler20 SOAR TESS (2019.53, d=455pc)
        654,  # 0.237", dmag 3.98, G=13.36, BP-RP=0.94, Lester21 Gemini 832nm (2020.91, d=582pc)
        # Close red M dwarfs with moderate contrast (0.16-0.23", dmag 0.65-0.95)
        6,    # 0.169", dmag 0.80, G=13.37, BP-RP=3.03 (M dwarf!), Clark24 POKEMON 832nm (2019.05)
        280,  # 0.170", dmag 0.88, G=13.86, BP-RP=3.16 (M dwarf!), Lamman20 Robo-AO i' (2017.38)
        268,  # 0.231", dmag 0.75, G=13.55, BP-RP=2.12 (M dwarf!), Lamman20 Robo-AO i' (2016.49, d=77pc)
        382,  # 0.097", dmag 0.93, G=14.04, BP-RP=0.86, Furlan17 DSSI 692nm (d=779pc)
        # Medium-wide (0.26-0.62", dmag 1-3) — RED M DWARFS (unobscured, mid-Gaia epochs)
        11,   # 0.289", dmag 1.29, G=14.11, BP-RP=2.85 (M dwarf!), Clark24 POKEMON 880nm (2017.80)
        324,  # 0.287", dmag 1.40, G=14.60, BP-RP=2.65 (M dwarf!), Lamman20 Robo-AO i' (2016.77)
        135,  # 0.298", dmag 2.00, G=15.43, BP-RP=4.01 (M dwarf!), Vrijmoet22 SOAR 2 ep (2019.5-2020.1, unresolved in GDR4!)
        305,  # 0.360", dmag 1.55, G=14.06, BP-RP=2.92 (M dwarf!), Lamman20 Robo-AO i' (2016.67)
        3,    # 0.391", dmag 1.25, G=14.41, BP-RP=3.77 (M dwarf!), Clark24 POKEMON 880nm (2017.80)
        199,  # 0.418", dmag 2.14, G=14.77, BP-RP=2.59 (M dwarf!), Lamman20 Robo-AO i' (2016.13)
        281,  # 0.593", dmag 2.65, G=14.25, BP-RP=2.59 (M dwarf!), Lamman20 Robo-AO i' (2017.38)
        19,   # 0.612", dmag 1.31, G=14.07, BP-RP=3.38 (M dwarf!), Clark24+Lamman20 2 ep (2016.2-2018.1)
        # Medium-wide (0.33-0.56", dmag 1-3) — MULTI-EPOCH KFOP/TFOP GOLD BENCHMARKS
        515,  # 0.329", dmag 1.15, G=13.21, BP-RP=0.92, Howell21+Lester21+Ziegler20 (3 surveys, 2019)
        351,  # 0.376", dmag 2.16, G=13.63, BP-RP=0.85, Colton21+Furlan17+Ziegler17 (4 ep, 2013-2017)
        346,  # 0.387", dmag 1.01, G=13.26, BP-RP=1.27, Colton21+Furlan17+Kraus16 (5 ep, 2012-2017)
        355,  # 0.556", dmag 2.93, G=13.42, BP-RP=1.34, Colton21+Furlan17 (2 ep, 2014.6-2016.9)
    ]

    sub_cand = cand[cand["sys_id"].isin(CURATED_SYS_IDS)].copy()
    sub_cand["order"] = sub_cand["sys_id"].map({k: i for i, k in enumerate(CURATED_SYS_IDS)})
    sub_cand = sub_cand.sort_values("order").reset_index(drop=True)

    sess = requests.Session()
    sess.headers["User-Agent"] = "cal211-research/1.0 (polite footer probe)"
    region_cache = {}
    footer_cache = {}
    probe_results = []
    probe_bytes_total = 0

    for _, r in sub_cand.iterrows():
        sid = int(r["source_id"])
        hp = hp_prefix(sid)
        reg, files = list_region_files(sess, hp, region_cache)
        if not files:
            res = {"found": False, "reason": "no_cdn_region"}
        else:
            res = locate_and_estimate(sess, files, sid, footer_cache)
        res["sys_id"] = int(r["sys_id"])
        res["source_id"] = sid
        res["G"] = round(float(r["phot_g_mean_mag"]), 3)
        res["bp_rp"] = round(float(r["bp_rp"]), 2) if pd.notna(r["bp_rp"]) else np.nan
        res["sep"] = round(float(r["sep_med"]), 3)
        res["dmag"] = round(float(r["dmag_med"]), 2) if pd.notna(r["dmag_med"]) else np.nan
        res["odd"] = int(r["ipd_frac_odd_win"]) if pd.notna(r["ipd_frac_odd_win"]) else -1
        res["cdn_region"] = reg
        probe_results.append(res)
        print(
            f"sys={res['sys_id']:3d} sid={sid:19d} G={res['G']:5.2f} bprp={str(res['bp_rp']):4s} "
            f"sep={res['sep']:.3f}\" dm={str(res['dmag']):4s} -> found={res['found']} "
            f"tr={res.get('n_transits',0):3d} est_MB={res.get('est_fetch_mb',0):6.1f} file={str(res.get('file',''))[-42:]}",
            flush=True,
        )

    probe_bytes_total = sum(info["rr"].bytes_read for info in footer_cache.values())
    print(f"\nTotal CDN probe network used: {probe_bytes_total/1e6:.2f} MB across {len(footer_cache)} files")
    found_list = [x for x in probe_results if x["found"]]
    print(f"Found in CDN: {len(found_list)} / {len(probe_results)}")
    print(f"Sum of est_fetch_mb for all {len(found_list)} found: {sum(x['est_fetch_mb'] for x in found_list):.1f} MB")

    # Check shared (file, rg) groups!
    rg_groups = {}
    for x in found_list:
        for d in x["rg_details"]:
            key = (x["file"], d["rg"])
            rg_groups.setdefault(key, []).append((x["sys_id"], d["pos_frac"], d["est_fetch_mb"]))
    shared = {k: v for k, v in rg_groups.items() if len(v) > 1}
    print(f"Shared (file, RG) groups: {len(shared)}")
    for k, v in shared.items():
        print("  SHARED:", k[0][-40:], "RG", k[1], "->", v)

    out_path = CAT_DIR / "cdn_probe_34.json"
    out_path.write_text(json.dumps({
        "probed_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "probe_network_bytes": probe_bytes_total,
        "results": probe_results,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
