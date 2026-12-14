"""
Step 1c: Complete metadata & header-only footprint audit for NEWFIRM 2015A-0048
covering EPIC 211904757 across ALL dates in 2015A-0048, using NOIRLab API
(zero pixel bytes downloaded).
"""
from __future__ import annotations

import json
import math
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import net_guard

OUT_DIR = Path("newfirm211/raw_meta")
TARGET_RA = 130.146463
TARGET_DEC = 18.796941


def noirlab_find(search: list, outfields: list, note: str, limit: int = 5000) -> list[dict]:
    url = f"https://astroarchive.noirlab.edu/api/adv_search/find/?limit={limit}&format=json"
    payload = {"outfields": outfields, "search": search}
    status, content, sha = net_guard.request_bytes(url, method="POST", json_body=payload, note=note)
    data = json.loads(content.decode("utf-8"))
    rows = data[1:] if isinstance(data, list) and len(data) > 1 else []
    return rows


def filter_near(rows: list[dict], max_arcmin: float = 22.0) -> list[dict]:
    near = []
    for r in rows:
        try:
            ra = float(r["ra_min"])
            dec = float(r["dec_min"])
        except (TypeError, ValueError):
            continue
        dra = (TARGET_RA - ra) * math.cos(math.radians(TARGET_DEC)) * 60.0
        ddec = (TARGET_DEC - dec) * 60.0
        if abs(dra) <= max_arcmin and abs(ddec) <= max_arcmin:
            r = dict(r)
            r["_dra_arcmin"] = round(dra, 3)
            r["_ddec_arcmin"] = round(ddec, 3)
            r["_sep_arcmin"] = round(math.hypot(dra, ddec), 3)
            near.append(r)
    return near


def probe_header_api(md5sum: str):
    """Test NOIRLab header-only API endpoints (zero pixels)."""
    candidates = [
        f"https://astroarchive.noirlab.edu/api/header/{md5sum}/",
        f"https://astroarchive.noirlab.edu/api/retrieve/{md5sum}/?hdus=0",
        f"https://astroarchive.noirlab.edu/api/adv_search/hdu_find/?limit=50&format=json",
    ]
    for url in candidates[:2]:
        try:
            st, content, sha = net_guard.request_bytes(url, method="GET", note=f"probe_hdr_{md5sum[:8]}")
            print(f"SUCCESS {url}: status={st}, len={len(content)}")
            if "header" in url:
                print(content[:1000].decode("utf-8", errors="replace"))
                (OUT_DIR / f"01c_sample_header_{md5sum[:8]}.json").write_bytes(content)
            return url
        except Exception as e:
            print(f"Probe {url} -> {e}")
    return None


if __name__ == "__main__":
    outfields = [
        "md5sum",
        "archive_filename",
        "original_filename",
        "proc_type",
        "prod_type",
        "ifilter",
        "exposure",
        "caldat",
        "dateobs_min",
        "dateobs_max",
        "ra_min",
        "ra_max",
        "dec_min",
        "dec_max",
        "filesize",
        "seeing",
        "depth",
        "url",
        "release_date",
    ]

    # 1. Query ALL dates of 2015A-0048 for instcal images (checks EVERY night of the program!)
    instcal_all = noirlab_find(
        search=[
            ["proposal", "2015A-0048"],
            ["instrument", "newfirm"],
            ["obs_type", "object"],
            ["proc_type", "instcal"],
            ["prod_type", "image"],
        ],
        outfields=outfields,
        note="noirlab_all_2015A0048_instcal_image",
    )
    print(f"ALL 2015A-0048 instcal images (all dates): {len(instcal_all)}")
    near_instcal = filter_near(instcal_all, max_arcmin=22.0)
    print(f"Within +/-22' of EPIC 211904757: {len(near_instcal)}")
    (OUT_DIR / "01c_noirlab_all_instcal_near.json").write_text(json.dumps(near_instcal, indent=2) + "\n")

    c = Counter((r.get("caldat"), r.get("ifilter")) for r in near_instcal)
    for k, v in sorted(c.items()):
        sub = [r for r in near_instcal if (r.get("caldat"), r.get("ifilter")) == k]
        dras = [r["_dra_arcmin"] for r in sub]
        ddecs = [r["_ddec_arcmin"] for r in sub]
        seeings = [r["seeing"] for r in sub if r.get("seeing") is not None]
        s_str = f"[{min(seeings):.2f}, {max(seeings):.2f}]\"" if seeings else "None"
        print(
            f"  {k}: n={v}, dRA=[{min(dras):+.2f}, {max(dras):+.2f}]', "
            f"dDec=[{min(ddecs):+.2f}, {max(ddecs):+.2f}]', seeing={s_str}"
        )

    # 2. Also query instcal dqmask, raw image, skysub image, stacked image for caldat = 2015-03-08 (and any other matching caldat!)
    matching_caldats = sorted(set(r["caldat"] for r in near_instcal if r.get("caldat")))
    print(f"\nMatching caldats: {matching_caldats}")
    extra_products = []
    for cd in matching_caldats:
        for ptype, prtype in [
            ("instcal", "dqmask"),
            ("instcal", "wtmap"),
            ("skysub", "image"),
            ("skysub", "dqmask"),
            ("stacked", "image"),
            ("stacked", "dqmask"),
            ("stacked", "expmap"),
            ("raw", "image"),
        ]:
            rows = noirlab_find(
                search=[
                    ["proposal", "2015A-0048"],
                    ["instrument", "newfirm"],
                    ["obs_type", "object"],
                    ["caldat", cd, cd],
                    ["proc_type", ptype],
                    ["prod_type", prtype],
                ],
                outfields=outfields,
                note=f"noirlab_{cd}_{ptype}_{prtype}",
            )
            near = filter_near(rows, max_arcmin=22.0)
            tot_mb = sum((r.get("filesize") or 0) for r in near) / 1e6
            print(f"  caldat={cd} ({ptype}, {prtype}): total={len(rows)}, near={len(near)} ({tot_mb:.1f} MB)")
            extra_products.extend(near)

    all_near = near_instcal + extra_products
    (OUT_DIR / "01c_noirlab_all_products_near.json").write_text(json.dumps(all_near, indent=2) + "\n")

    # 3. Probe header-only API on one KXs instcal file
    k_rows = [r for r in near_instcal if r.get("ifilter") == "KXs"]
    if k_rows:
        sample = k_rows[0]
        print(f"\nProbing header API on {sample['archive_filename']} (md5={sample['md5sum']})...")
        probe_header_api(sample["md5sum"])
