#!/usr/bin/env python3
"""Step 4c: Schema-verified Lamman+2020 (J/AJ/159/139 Robo-AO M-dwarf multiplicity), Yang&Liu+2019 (J/ApJS/241/29) summary, Zooniverse KIC check."""
import json
import re
import time
import urllib.parse
from audit_client import AuditClient, TARGETS
from step2_vizier_schemas import VIZIER_VOTABLE, parse_votable_schemas
from step3b_vizier_complete import VIZIER_ASU, FORBIDDEN_COL_RE, fetch_with_stdb_retry

ZOO_HEADERS = {
    "Accept": "application/vnd.api+json; version=1",
    "Content-Type": "application/json",
}


def fetch_schema_retry(client, cat, max_attempts=6):
    safe = cat.replace("/", "_")
    q = urllib.parse.urlencode({"-source": cat, "-out.max": "0", "-out.all": "1"})
    url = f"{VIZIER_VOTABLE}?{q}"
    for a in range(1, max_attempts + 1):
        p, rec = client.fetch(url, label=f"schema_{safe}_a{a}", save_relpath=f"bibfb6/raw/schemas/{safe}.xml")
        if rec.get("status") == 429:
            return {}
        if p and b"STDB_ERR" not in p and b"QUERY_STATUS=ERROR" not in p:
            parsed = parse_votable_schemas(p)
            if parsed:
                return parsed
        time.sleep(1.5)
    return {}


def main():
    client = AuditClient()
    with open("bibfb6/parsed/vizier_schemas.json") as f:
        all_schemas = json.load(f)

    out = {"lamman_2020": {}, "yang_liu_2019": {}, "zooniverse_kic_pht": {}, "gaia_9991488_vclass": None}

    # 1. Schema-check J/AJ/159/139 (Lamman+2020 Robo-AO M-dwarf multiplicity survey)
    lam_schemas = fetch_schema_retry(client, "J/AJ/159/139")
    for tname, info in lam_schemas.items():
        all_schemas[tname] = info
        fnames = [f["name"] for f in info["fields"]]
        print(f"[SCHEMA] {tname} ({len(fnames)} cols): {fnames}")

    # Query every table in J/AJ/159/139 with allowlisted static columns (explicitly excluding Date/Epoch/MJD/JD/RV)
    for tname, info in lam_schemas.items():
        cols = [
            f["name"] for f in info["fields"]
            if not FORBIDDEN_COL_RE.search(f["name"])
            and not re.search(r"(date|jd|time|obs|epoch|rv|vel|file|fits|simbad)", f["name"], re.I)
            and f["name"] != "recno"
        ][:20]
        if not cols:
            continue
        safe_tbl = tname.replace("/", "_")
        for t in TARGETS:
            kic = t["kic"]
            # Lamman+2020 primarily covers nearby M dwarfs (especially KIC 5002836 & 5442725, check all 6)
            q = urllib.parse.urlencode({
                "-source": tname,
                "-c": f"{t['ra']} {t['dec']:+}",
                "-c.rs": "10",
                "-out": ",".join(cols),
                "-out.add": "_r",
                "-out.max": "20",
            })
            rows, err = fetch_with_stdb_retry(
                client, f"{VIZIER_ASU}?{q}", f"vizier_{safe_tbl}_KIC{kic}", f"bibfb6/raw/vizier/{safe_tbl}__KIC{kic}.tsv", max_stdb_attempts=6
            )
            if rows:
                out["lamman_2020"].setdefault(kic, {})[tname] = rows
                print(f"[LAMMAN HIT] {tname} KIC {kic}: {rows}")

    # 2. Schema-check J/ApJS/241/29 (Yang & Liu 2019 Kepler flare catalog) - ONLY summary table (NO individual flare times!)
    yl_schemas = fetch_schema_retry(client, "J/ApJS/241/29")
    for tname, info in yl_schemas.items():
        all_schemas[tname] = info
        fnames = [f["name"] for f in info["fields"]]
        print(f"[SCHEMA] {tname} ({len(fnames)} cols): {fnames}")
        # Only query if it looks like a per-star summary (has KIC and Nflare/Nfl/Num, NOT start/end/peak time!)
        if "KIC" in fnames and not any(re.search(r"(st|ed|pk|peak|bjd|bkjd|time|dur)", c, re.I) for c in fnames):
            safe_cols = [c for c in fnames if not FORBIDDEN_COL_RE.search(c) and c not in ("recno", "Simbad")][:15]
            safe_tbl = tname.replace("/", "_")
            for t in TARGETS:
                kic = t["kic"]
                q = urllib.parse.urlencode({"-source": tname, "KIC": kic, "-out": ",".join(safe_cols), "-out.max": "5"})
                rows, err = fetch_with_stdb_retry(
                    client, f"{VIZIER_ASU}?{q}", f"vizier_{safe_tbl}_KIC{kic}", f"bibfb6/raw/vizier/{safe_tbl}__KIC{kic}.tsv", max_stdb_attempts=5
                )
                if rows:
                    out["yang_liu_2019"].setdefault(kic, {})[tname] = rows
                    print(f"[YANGLIU HIT] {tname} KIC {kic}: {rows}")

    # 3. Gaia DR3 vclassre cone check for KIC 9991488
    q = urllib.parse.urlencode({
        "-source": "I/358/vclassre",
        "-c": "281.06805 +46.974682",
        "-c.rs": "5",
        "-out": "Source,Classifier,Class,ClassSc",
        "-out.add": "_r",
        "-out.max": "5",
    })
    rows, err = fetch_with_stdb_retry(
        client, f"{VIZIER_ASU}?{q}", "vizier_vclassre_cone_KIC9991488", "bibfb6/raw/vizier/I_358_vclassre_cone__KIC9991488.tsv", max_stdb_attempts=5
    )
    out["gaia_9991488_vclass"] = {"rows": rows, "error": err}
    print(f"[GAIA VCLASS 9991488] {out['gaia_9991488_vclass']}")

    # 4. Zooniverse Planet Hunters TESS search by KIC ID too
    for t in TARGETS:
        kic = t["kic"]
        q = urllib.parse.urlencode({"section": "project-7929", "query": kic, "page_size": "20"})
        p, rec = client.fetch(
            f"https://talk.zooniverse.org/searches?{q}",
            label=f"zoo_pht_KIC{kic}",
            save_relpath=f"bibfb6/raw/zooniverse/pht__KIC{kic}.json",
            headers=ZOO_HEADERS,
        )
        hits = []
        if p:
            data = json.loads(p.decode("utf-8", errors="replace"))
            for s in data.get("searches", []):
                hits.append({
                    "id": s.get("id"),
                    "discussion_id": s.get("discussion_id"),
                    "focus_id": s.get("focus_id"),
                    "user_login": s.get("user_login"),
                    "created_at": s.get("created_at"),
                    "body": (s.get("body") or "")[:400],
                })
        out["zooniverse_kic_pht"][kic] = {"status": rec.get("status"), "count": len(hits), "hits": hits}
        print(f"[ZOO PHT KIC] KIC {kic}: status={rec.get('status')} hits={len(hits)}")

    with open("bibfb6/parsed/vizier_schemas.json", "w") as f:
        json.dump(all_schemas, f, indent=2)
    with open("bibfb6/parsed/step4c_lamman_extra.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE step4c! total_bytes={client.total_bytes}")


if __name__ == "__main__":
    main()
