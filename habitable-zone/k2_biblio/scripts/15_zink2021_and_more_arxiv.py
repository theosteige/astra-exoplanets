#!/usr/bin/env python3
"""
15_zink2021_and_more_arxiv.py
Portable script that:
  1. Queries VizieR J/AJ/162/259/table2 (Zink+2021 Scaling K2 IV C1-C18 searched targets)
     for EPIC 212609826 and neighbor EPIC 212608294, plus verifies the `planet` flag column
     against a positive-control planet host from J/AJ/162/259/table1.
  2. Audits arXiv source tarballs for Christiansen+2022 (2203.02087), Eisner+2021 (2010.02944),
     del Ser+2020 TFAW I (2008.05749), del Ser+2022 TFAW II (2210.12141),
     and LaCourse+2018 RNAAS K2 single transits (1802.01563).

STRICT POLICY: Metadata and catalog tables ONLY. Zero flux, light curve, pixel, or RV downloads.
"""

import io
import json
import tarfile
import urllib.request
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
HEADERS = {"User-Agent": "k2-biblio-audit/1.0 (metadata-only bibliographic check)"}
CHECK_IDS = ["212609826", "178927572", "3623596635563322112", "212608294", "178927571", "952846215"]


def get_bytes(url: str, timeout: int = 60) -> bytes:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def parse_tsv(txt: str):
    lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 4:
        return []
    hdrs = [h.strip() for h in lines[0].split("\t")]
    rows = []
    for ln in lines[3:]:
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) < len(hdrs):
            parts += [""] * (len(hdrs) - len(parts))
        rows.append(dict(zip(hdrs, parts)))
    return rows


def main():
    out = {"zink2021_table2": {}, "arxiv_extra": {}}

    # Target + neighbor + positive control (first candidate from table1)
    t1_txt = get_bytes("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/162/259/table1&-out.max=2").decode("utf-8", "replace")
    t1_rows = parse_tsv(t1_txt)
    pos_epic = t1_rows[0]["EPIC"] if t1_rows else "201110617"

    for label, epic in [("target", "212609826"), ("neighbor", "212608294"), ("positive_control", pos_epic)]:
        txt = get_bytes(f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/162/259/table2&EPIC={epic}&-out.max=10").decode("utf-8", "replace")
        rows = parse_tsv(txt)
        out["zink2021_table2"][label] = {"epic": epic, "rows": rows}
        print(f"  Zink+2021 table2 [{label} EPIC {epic}]: {rows}")

    for aid, desc in [
        ("2203.02087", "Christiansen+2022 Scaling K2 V"),
        ("2010.02944", "Eisner+2021 Planet Hunters TESS II"),
        ("2008.05749", "del Ser+2020 TFAW Survey I"),
        ("2210.12141", "del Ser+2022 TFAW Survey II"),
        ("1802.01563", "LaCourse+2018 RNAAS K2 single transits"),
    ]:
        try:
            raw = get_bytes(f"https://arxiv.org/e-print/{aid}", timeout=60)
            hits = []
            nfiles = 0
            try:
                with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
                    for m in tf.getmembers():
                        if m.isfile() and any(m.name.lower().endswith(e) for e in (".tex", ".txt", ".dat", ".csv", ".tsv", ".tbl", ".tab")):
                            nfiles += 1
                            txt = tf.extractfile(m).read().decode("utf-8", "replace")
                            for cid in CHECK_IDS:
                                if cid in txt:
                                    hits.append({"file": m.name, "id": cid})
            except tarfile.TarError:
                nfiles = 1
                txt = raw.decode("utf-8", "replace")
                for cid in CHECK_IDS:
                    if cid in txt:
                        hits.append({"file": "single", "id": cid})
            out["arxiv_extra"][aid] = {"desc": desc, "bytes": len(raw), "nfiles": nfiles, "hits": hits}
            print(f"  arXiv:{aid} ({desc}): {nfiles} files, hits={hits}")
        except Exception as e:
            out["arxiv_extra"][aid] = {"desc": desc, "error": str(e)}
            print(f"  arXiv:{aid} ERR: {e}")

    (OUT_DIR / "zink2021_table2_and_extra_arxiv.json").write_text(json.dumps(out, indent=2))
    print("Saved zink2021_table2_and_extra_arxiv.json")


if __name__ == "__main__":
    main()
