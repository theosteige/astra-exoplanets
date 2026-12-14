#!/usr/bin/env python3
"""
Step 5:
1. Fixed SIMBAD TAP bibliography for target, EPIC 211718187.01, and neighbors.
2. Fixed Gaia DR4 gaia_source (static non-RV non-epoch) + parsed Step 2 DR4 vari/spurious rows.
3. TIC v8.2 (IV/39/tic82), AllWISE (II/328), 2MASS (II/246), UCAC4 (I/322A) static aliases.
4. Full-text verification of Castro-Gonzalez et al. (2022) K2-OjOS via Univ. of Oviedo
   open-access repository (digibuo.uniovi.es, handle 10651/63043; NO arxiv.org; C16-scrubbed).
5. Verify J/AJ/170/183 (Hardegree-Ullman+2025, Scaling K2 VIII) all sub-tables (C16-blind)
   and check ExoMiner++ TESS SPOC (Zenodo 15466293) for TIC 437043712.
6. Sanitize 03_vizier_k2_surveys_c16blind.json direct_epic_queries so only genuine target
   matches (if any) are stored (removing unrelated non-target rows returned when a VizieR
   table lacked an 'EPIC' column).

Single-threaded, no bytecode, no arxiv.org, C16-blind, zero flux/LC/images/spectra/RV/Gaia epochs.
"""
import io
import json
import os
import re
import subprocess
import tempfile
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.makedirs("bib187/data", exist_ok=True)

TARGET = {
    "epic": "211718187",
    "tic": "437043712",
    "gaia": "610656186698542336",
    "twomass": "08565583+1609374",
    "ra_deg": 134.23266022,
    "dec_deg": 16.16033299,
}

C16_RE = re.compile(r"\b(?:C16|Campaign\s*16|GO16\d{3})\b", re.IGNORECASE)


def http_get(url, data=None, timeout=25, max_bytes=12_000_000):
    if "arxiv.org" in url.lower():
        return {"ok": False, "error": "BLOCKED: arxiv.org prohibited"}
    hdrs = {"User-Agent": "bib187-novelty-audit/1.0 (metadata-only; c16-blind)"}
    if data is not None:
        encoded = urllib.parse.urlencode(data).encode("utf-8")
        req = urllib.request.Request(url, data=encoded, headers=hdrs)
    else:
        req = urllib.request.Request(url, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read(max_bytes + 1)
            return {"ok": True, "status": resp.getcode(), "bytes": raw[:max_bytes], "truncated": len(raw) > max_bytes}
    except Exception as e:
        return {"ok": False, "error": str(e)}


def tap_dict_rows(endpoints, adql, timeout=25):
    last = None
    for ep in endpoints:
        res = http_get(
            ep,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
            timeout=timeout,
        )
        if res.get("ok"):
            d = json.loads(res["bytes"].decode("utf-8", errors="replace"))
            cols = [c["name"] for c in d.get("metadata", [])]
            rows = [dict(zip(cols, r)) for r in d.get("data", [])]
            return {"ok": True, "endpoint": ep, "n_rows": len(rows), "rows": rows}
        last = {"ok": False, "endpoint": ep, "error": res.get("error")}
    return last


def vizier_cone_tsv(source, ra, dec, radius=20.0, out_cols=None):
    params = {
        "-source": source,
        "-c": f"{ra:.7f} {dec:+.7f}",
        "-c.rs": str(radius),
        "-out.add": "_r",
        "-out.max": "30",
    }
    if out_cols:
        params["-out"] = out_cols
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(params)
    res = http_get(url, timeout=25)
    if not res.get("ok"):
        return res
    txt = res["bytes"].decode("utf-8", errors="replace")
    tables = []
    cur_t = source
    hdr = None
    rows = []
    for ln in txt.splitlines():
        if ln.startswith("#Table:") or ln.startswith("#RESOURCE"):
            if hdr is not None:
                tables.append({"table": cur_t, "rows": rows})
                hdr, rows = None, []
            cur_t = ln.strip()
            continue
        if not ln.strip() or ln.startswith("#"):
            continue
        parts = [p.strip() for p in ln.split("\t")]
        if hdr is None:
            hdr = parts
            continue
        if set(ln.replace("\t", "").strip()) <= {"-"}:
            continue
        if not rows and hdr and hdr[0] == "_r":
            try:
                float(parts[0])
            except ValueError:
                continue
        row = dict(zip(hdr, parts))
        # C16-blind guard
        camp = str(row.get("Camp", row.get("C", row.get("Campaign", "")))).strip()
        if camp in ("16", "C16"):
            continue
        rows.append(row)
    if hdr is not None:
        tables.append({"table": cur_t, "rows": rows})
    return {"ok": True, "source": source, "tables": tables}


def audit_k2_ojos_uniovi():
    """
    Verify Castro-Gonzalez et al. (2022) K2-OjOS full text via University of Oviedo
    open-access institutional repository (digibuo.uniovi.es/dspace/handle/10651/63043).
    Never hits arxiv.org; never saves PDF to disk; scrubs C16 lines in snippets.
    """
    handle_url = "https://digibuo.uniovi.es/dspace/handle/10651/63043"
    res = http_get(handle_url, timeout=25)
    if not res.get("ok"):
        return {"ok": False, "stage": "handle_page", "error": res.get("error")}
    html = res["bytes"].decode("utf-8", errors="replace")
    pdf_links = sorted(set(re.findall(r'href="([^"]+\.pdf[^"]*)"', html, re.I)))
    if not pdf_links:
        return {"ok": False, "stage": "no_pdf_link", "url": handle_url}
    pdf_url = pdf_links[0]
    if pdf_url.startswith("/"):
        pdf_url = "https://digibuo.uniovi.es" + pdf_url
    elif not pdf_url.startswith("http"):
        pdf_url = "https://digibuo.uniovi.es/dspace/" + pdf_url

    res_pdf = http_get(pdf_url, timeout=35, max_bytes=15_000_000)
    if not res_pdf.get("ok"):
        return {"ok": False, "stage": "pdf_download", "pdf_url": pdf_url, "error": res_pdf.get("error")}

    # Extract text via pdftotext or pypdf in memory/temp without retaining PDF
    text = ""
    method = None
    try:
        with tempfile.NamedTemporaryFile(suffix=".pdf", delete=True) as tf:
            tf.write(res_pdf["bytes"])
            tf.flush()
            p = subprocess.run(["pdftotext", tf.name, "-"], capture_output=True, text=True, timeout=25)
            if p.returncode == 0 and len(p.stdout) > 500:
                text = p.stdout
                method = "pdftotext"
    except Exception:
        pass

    if not text:
        try:
            import pypdf
            reader = pypdf.PdfReader(io.BytesIO(res_pdf["bytes"]))
            text = "\n".join((pg.extract_text() or "") for pg in reader.pages)
            method = "pypdf"
        except Exception as e:
            return {"ok": False, "stage": "pdf_extract", "pdf_url": pdf_url, "bytes": len(res_pdf["bytes"]), "error": str(e)}

    # Verify paper identity & search for target IDs + period/epoch
    epics_in_paper = sorted(set(re.findall(r"\b21\d{7}\b", text)))
    id_hits = []
    for pat in ["211718187", "437043712", "610656186698542336", "08565583+1609374"]:
        for m in re.finditer(re.escape(pat), text):
            s = max(0, m.start() - 120)
            e = min(len(text), m.end() + 120)
            snip = re.sub(r"\s+", " ", text[s:e])
            if C16_RE.search(snip):
                snip = "[C16-REDACTED] " + pat
            id_hits.append({"pat": pat, "snippet": snip})
    ephem_hits = []
    for pat in ["43.878", "43.88", "21.939", "21.94", "2327.81", "2371.69", "3424.76", "3468.64", "5.5163"]:
        for m in re.finditer(re.escape(pat), text):
            s = max(0, m.start() - 100)
            e = min(len(text), m.end() + 100)
            snip = re.sub(r"\s+", " ", text[s:e])
            if not C16_RE.search(snip):
                ephem_hits.append({"pat": pat, "snippet": snip})

    return {
        "ok": True,
        "pdf_url": pdf_url,
        "pdf_bytes": len(res_pdf["bytes"]),
        "extract_method": method,
        "text_chars": len(text),
        "unique_epic_21x_count": len(epics_in_paper),
        "sample_epics_positive_control": epics_in_paper[:12],
        "target_in_epics": "211718187" in epics_in_paper,
        "id_hits": id_hits,
        "ephem_hits": ephem_hits[:10],
    }


def audit_exominer_plusplus_tic():
    """Fast chunk-stream check of ExoMiner++ Zenodo 15466293 CSVs for TIC 437043712 (pure TESS, zero K2/C16)."""
    res = http_get("https://zenodo.org/api/records/15466293", timeout=20)
    if not res.get("ok"):
        return {"ok": False, "error": res.get("error")}
    rec = json.loads(res["bytes"].decode("utf-8", errors="replace"))
    out = {"record_id": 15466293, "doi": rec.get("doi"), "files_checked": []}
    for fobj in rec.get("files", []):
        key = fobj.get("key", "")
        sz = fobj.get("size", 0)
        link = fobj.get("links", {}).get("self")
        if not key.lower().endswith(".csv") or not link or sz > 60_000_000:
            continue
        print(f"    streaming {key} ({sz/1e6:.1f} MB)...", flush=True)
        try:
            req = urllib.request.Request(link, headers={"User-Agent": "bib187-novelty-audit/1.0"})
            hits = []
            nrows = 0
            buf = b""
            needle = b"437043712"
            t0 = __import__("time").monotonic()
            timed_out = False
            with urllib.request.urlopen(req, timeout=15) as resp:
                while True:
                    if __import__("time").monotonic() - t0 > 20.0:
                        timed_out = True
                        break
                    chunk = resp.read(262144)
                    if not chunk:
                        break
                    data = buf + chunk
                    lines = data.split(b"\n")
                    buf = lines.pop()
                    nrows += len(lines)
                    if needle in data:
                        for ln in lines:
                            if needle in ln:
                                hits.append(ln.decode("utf-8", errors="replace")[:400])
                if buf and not timed_out:
                    nrows += 1
                    if needle in buf:
                        hits.append(buf.decode("utf-8", errors="replace")[:400])
            out["files_checked"].append({
                "file": key,
                "rows_scanned": max(0, nrows - 1),
                "complete": not timed_out,
                "tic_437043712_hits": hits,
            })
        except Exception as e:
            out["files_checked"].append({"file": key, "error": str(e)})
    return out


def sanitize_step3_direct_queries():
    p3 = "bib187/data/03_vizier_k2_surveys_c16blind.json"
    if not os.path.exists(p3):
        return {"skipped": "file_missing"}
    d3 = json.load(open(p3))
    summary = {}
    for label, entry in d3.get("direct_epic_queries", {}).items():
        if not entry.get("ok"):
            continue
        matched_tables = []
        total_matched = 0
        for t in entry.get("tables", []):
            mrows = [
                r for r in t.get("rows", [])
                if any("211718187" in str(v) or "437043712" in str(v) for v in r.values())
            ]
            if mrows:
                matched_tables.append({"table": t["table"], "n_rows": len(mrows), "rows": mrows})
                total_matched += len(mrows)
        entry["total_non_c16_rows"] = total_matched
        entry["tables"] = matched_tables
        summary[label] = total_matched
    with open(p3, "w") as f:
        json.dump(d3, f, indent=2)
    return summary


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": TARGET,
    }

    print("[Step 5.1] Fixed SIMBAD bibliography...", flush=True)
    simbad_eps = [
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
    ]
    out["simbad_target_bib"] = tap_dict_rows(
        simbad_eps,
        """
        SELECT h.oidref, b.main_id, b.otype, r.bibcode, r.title
        FROM has_ref AS h
        JOIN basic AS b ON h.oidref = b.oid
        JOIN ref AS r ON h.oidbibref = r.oidbib
        WHERE h.oidref IN (17421223, 17422336)
        ORDER BY r.bibcode DESC
        """,
    )
    out["simbad_neighbor_bib"] = tap_dict_rows(
        simbad_eps,
        """
        SELECT h.oidref, b.main_id, b.otype, r.bibcode, r.title
        FROM has_ref AS h
        JOIN basic AS b ON h.oidref = b.oid
        JOIN ref AS r ON h.oidbibref = r.oidbib
        WHERE h.oidref IN (24153524, 12261625, 18642622)
        ORDER BY h.oidref, r.bibcode DESC
        """,
    )

    print("[Step 5.2] Fixed Gaia DR4 gaia_source & parsed Step 2 DR4 rows...", flush=True)
    gaia_eps = ["https://gea.esac.esa.int/tap-server/tap/sync"]
    gid = TARGET["gaia"]
    out["gaia_dr4_source"] = tap_dict_rows(
        gaia_eps,
        f"""
        SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
               phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
               ipd_frac_multi_peak, phot_variable_flag, non_single_star
        FROM gaiadr4.gaia_source
        WHERE source_id = {gid}
        """,
    )
    if not out["gaia_dr4_source"].get("ok"):
        out["gaia_dr4_source"] = tap_dict_rows(
            gaia_eps,
            f"""
            SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
                   phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
                   phot_variable_flag
            FROM gaiadr4.gaia_source
            WHERE source_id = {gid}
            """,
        )

    p2 = "bib187/data/02_simbad_bib_gaia_vsx_eb.json"
    if os.path.exists(p2):
        d2 = json.load(open(p2))
        parsed_g4 = {}
        for tbl in ("gaiadr4.vari_classifier_result", "gaiadr4.spurious_signal"):
            entry = d2.get("gaia_static", {}).get("dr4", {}).get(tbl, {})
            if entry.get("ok"):
                cols = [c["name"] for c in entry["data"].get("metadata", [])]
                rows = [dict(zip(cols, r)) for r in entry["data"].get("data", [])]
                parsed_g4[tbl] = rows
        nb_vc = d2.get("gaia_static", {}).get("neighbors_120arcsec", {}).get("gaiadr4.vari_classifier_result", {})
        if nb_vc.get("ok"):
            cols = [c["name"] for c in nb_vc["data"].get("metadata", [])]
            parsed_g4["neighbor_vari_classifier_result"] = [dict(zip(cols, r)) for r in nb_vc["data"].get("data", [])]
        out["parsed_gaia_dr4_tables"] = parsed_g4

    print("[Step 5.3] Static aliases (TIC v8.2, AllWISE, 2MASS, UCAC4, J/AJ/170/183)...", flush=True)
    ra, dec = TARGET["ra_deg"], TARGET["dec_deg"]
    out["tic82_60arcsec"] = vizier_cone_tsv("IV/39/tic82", ra, dec, radius=60.0)
    out["allwise_10arcsec"] = vizier_cone_tsv("II/328/allwise", ra, dec, radius=10.0)
    out["twomass_10arcsec"] = vizier_cone_tsv("II/246/out", ra, dec, radius=10.0)
    out["ucac4_10arcsec"] = vizier_cone_tsv("I/322A/out", ra, dec, radius=10.0)
    out["hardegree_ullman_2025_all"] = vizier_cone_tsv("J/AJ/170/183", ra, dec, radius=60.0)

    print("[Step 5.4] Full-text K2-OjOS (Castro-Gonzalez+2022) via digibuo.uniovi.es...", flush=True)
    out["k2_ojos_uniovi_fulltext"] = audit_k2_ojos_uniovi()

    print("[Step 5.5] ExoMiner++ TESS SPOC (Zenodo 15466293) stream check...", flush=True)
    out["exominer_plusplus_tess"] = audit_exominer_plusplus_tic()

    print("[Step 5.5b] Live Zenodo check for ALL creators matching 'Santoni, Giorgio'...", flush=True)
    zres = http_get("https://zenodo.org/api/records?q=creators.name%3A%22Santoni%2C%20Giorgio%22&sort=mostrecent&size=30", timeout=20)
    if zres.get("ok"):
        zd = json.loads(zres["bytes"].decode("utf-8", errors="replace"))
        out["zenodo_giorgio_santoni_all"] = {
            "total": zd.get("hits", {}).get("total"),
            "records": [
                {
                    "id": h.get("id"),
                    "doi": h.get("doi"),
                    "pub_date": h.get("metadata", {}).get("publication_date"),
                    "title": h.get("metadata", {}).get("title"),
                    "has_target_id": any(t in json.dumps(h) for t in ("211718187", "437043712", "610656186698542336")),
                }
                for h in zd.get("hits", {}).get("hits", [])
            ],
        }
    else:
        out["zenodo_giorgio_santoni_all"] = zres

    print("[Step 5.6] Sanitizing Step 3 direct_epic_queries...", flush=True)
    out["step3_sanitized_direct_counts"] = sanitize_step3_direct_queries()

    out_path = "bib187/data/05_fix_simbad_gaia4_tic82_aliases.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}", flush=True)

    # Compact console summary
    print("SIMBAD target bib:", json.dumps(out["simbad_target_bib"], indent=2))
    print("Gaia DR4 source:", json.dumps(out["gaia_dr4_source"], indent=2))
    vc = out.get("parsed_gaia_dr4_tables", {}).get("gaiadr4.vari_classifier_result", [])
    if vc:
        row = vc[0]
        key_fields = {
            k: v for k, v in row.items()
            if not k.startswith("prob_") or k in ("prob_ep", "prob_ecl", "prob_solarlike") or (isinstance(v, (int, float)) and v >= 0.001)
        }
        print("Gaia DR4 vari_classifier_result:", json.dumps(key_fields, indent=2))
    print("K2-OjOS full-text audit:", json.dumps(out["k2_ojos_uniovi_fulltext"], indent=2))
    print("ExoMiner++ TESS audit:", json.dumps(out["exominer_plusplus_tess"], indent=2))
    print("Step 3 sanitized direct counts:", out["step3_sanitized_direct_counts"])


if __name__ == "__main__":
    main()
