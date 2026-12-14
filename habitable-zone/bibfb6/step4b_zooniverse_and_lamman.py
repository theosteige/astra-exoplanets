#!/usr/bin/env python3
"""Step 4b: Zooniverse Talk (with exact section=project-<id>), Gaia vclassre for KIC 9991488, GCNS binaries, Lamman+2020 VizieR check."""
import json
import urllib.parse
from audit_client import AuditClient, TARGETS
from step3b_vizier_complete import VIZIER_ASU, fetch_with_stdb_retry

ZOO_HEADERS = {
    "Accept": "application/vnd.api+json; version=1",
    "Content-Type": "application/json",
}


def main():
    client = AuditClient()
    out = {"zooniverse_projects": {}, "zooniverse_searches": {}, "gaia_9991488_var": None, "gcns_binaries": {}, "lamman_vizier_check": None}

    # 1. Resolve Zooniverse project IDs for Planet Hunters TESS & Eclipsing Binary Patrol
    for slug in ("nora-dot-eisner/planet-hunters-tess", "vbkostov/eclipsing-binary-patrol"):
        q = urllib.parse.urlencode({"slug": slug})
        p, rec = client.fetch(
            f"https://www.zooniverse.org/api/projects?{q}",
            label=f"zoo_proj_{slug.split('/')[-1]}",
            save_relpath=f"bibfb6/raw/zooniverse/proj_{slug.split('/')[-1]}.json",
            headers=ZOO_HEADERS,
        )
        if p:
            data = json.loads(p.decode("utf-8", errors="replace"))
            projs = data.get("projects", [])
            if projs:
                pid = projs[0]["id"]
                out["zooniverse_projects"][slug] = {"id": pid, "display_name": projs[0].get("display_name")}
                print(f"[ZOO PROJ] {slug} -> project-{pid} ({projs[0].get('display_name')})")

    # 2. Search Zooniverse Talk per project for each target TIC (and KIC)
    for slug, pinfo in out["zooniverse_projects"].items():
        pid = pinfo["id"]
        sec = f"project-{pid}"
        short = slug.split("/")[-1]
        for t in TARGETS:
            kic, tic = t["kic"], t["tic"]
            q = urllib.parse.urlencode({"section": sec, "query": tic, "page_size": "20"})
            p, rec = client.fetch(
                f"https://talk.zooniverse.org/searches?{q}",
                label=f"zoo_{short}_TIC{tic}",
                save_relpath=f"bibfb6/raw/zooniverse/{short}__TIC{tic}.json",
                headers=ZOO_HEADERS,
            )
            hits = []
            if p:
                data = json.loads(p.decode("utf-8", errors="replace"))
                for s in data.get("searches", []):
                    hits.append({
                        "type": s.get("type"),
                        "title": s.get("title"),
                        "body_snippet": (s.get("body") or "")[:300],
                        "discussion_id": s.get("discussion_id"),
                        "created_at": s.get("created_at"),
                    })
            out["zooniverse_searches"].setdefault(kic, {})[short] = {
                "section": sec, "query": tic, "status": rec.get("status"), "count": len(hits), "hits": hits
            }
            print(f"[ZOO] {short} TIC {tic} (KIC {kic}): status={rec.get('status')} hits={len(hits)}")

    # 3. Gaia DR3 vclassre for KIC 9991488 (VarFlag=VARIABLE)
    q = urllib.parse.urlencode({
        "-source": "I/358/vclassre",
        "Source": "2119212833229703936",
        "-out": "Source,Classifier,Class,ClassSc",
        "-out.max": "10",
    })
    rows, err = fetch_with_stdb_retry(
        client, f"{VIZIER_ASU}?{q}", "vizier_vclassre_KIC9991488", "bibfb6/raw/vizier/I_358_vclassre__SRC2119212833229703936.tsv", max_stdb_attempts=6
    )
    out["gaia_9991488_var"] = {"rows": rows, "error": err}
    print(f"[GAIA VAR 9991488] rows={rows} err={err}")

    # 4. GCNS binary table (J/A+A/649/A6/table3) for 4 nearby (<100 pc) targets
    for t in TARGETS:
        if t["kic"] not in ("5002836", "5442725", "7298281", "9991488"):
            continue
        kic, gdr3 = t["kic"], t["gaia_dr3"]
        found = []
        for col in ("SourceID1", "SourceID2"):
            q = urllib.parse.urlencode({
                "-source": "J/A+A/649/A6/table3",
                col: gdr3,
                "-out": "SourceID1,SourceID2,Sep,magDiff,projSep,binary,bound",
                "-out.max": "5",
            })
            rows, err = fetch_with_stdb_retry(
                client, f"{VIZIER_ASU}?{q}", f"vizier_gcns_{col}_KIC{kic}", f"bibfb6/raw/vizier/gcns_{col}__KIC{kic}.tsv", max_stdb_attempts=5
            )
            if rows:
                found.extend(rows)
        out["gcns_binaries"][kic] = found
        print(f"[GCNS BIN] KIC {kic}: {len(found)} hit(s) {found}")

    # 5. Check VizieR catalog metadata for Lamman+2020 Robo-AO M-dwarf survey (zero rows, schema only!)
    q = urllib.parse.urlencode({"-words": "Lamman Robo-AO", "-out.max": "0"})
    p, rec = client.fetch(
        f"https://vizier.cfa.harvard.edu/viz-bin/votable?{q}",
        label="vizier_meta_lamman2020",
        save_relpath="bibfb6/raw/schemas/search_lamman2020.xml",
    )
    if p:
        txt = p.decode("utf-8", errors="replace")
        import re
        cats = re.findall(r'<RESOURCE[^>]*name="([^"]+)"', txt)
        out["lamman_vizier_check"] = cats[:20]
        print(f"[LAMMAN VIZIER META] found resources: {cats[:20]}")

    with open("bibfb6/parsed/step4b_extra.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE step4b! total_bytes={client.total_bytes}")


if __name__ == "__main__":
    main()
