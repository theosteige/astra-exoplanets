#!/usr/bin/env python3
"""Step 4: Literature abstracts (Europe PMC, Crossref) and Zooniverse Talk static metadata searches."""
import json
import os
import urllib.parse
from audit_client import AuditClient, TARGETS

SPECIAL_NAMES = {
    "5002836": ["LP 230-38", "NLTT 47637", "LSPM J1917+4007"],
    "5442725": ["LSPM J1920+4039"],
    "7298281": ["LSPM J1945+4251"],
    "9991488": ["2MASS J18441633+4658288"],
    "10426116": ["2MASS J19555189+4733046"],
    "11013072": ["2MASS J18474004+4833009"],
}

KEY_DOIS = [
    ("Lamman2020_RoboAO_Mdwarf", "10.3847/1538-3881/ab6ef1"),
    ("YangLiu2019_KeplerFlares", "10.3847/1538-4365/ab0d28"),
    ("Boyle2021_DiskEchoes", "10.3847/1538-3881/ac05be"),
    ("Gan2025_GiantPlanetsMdwarfs", "10.3847/1538-4365/ad9c65"),
    ("Yang2025_FlaringLatitudes", "10.1051/0004-6361/202453120"),
    ("Santos2019_MK_Rotation", "10.3847/1538-4365/ab3b56"),
    ("Mathur2023_SphAge", "10.3847/1538-4357/acd118"),
]


def main():
    client = AuditClient()
    out = {
        "europepmc": {},
        "crossref_search": {},
        "crossref_dois": {},
        "zooniverse_talk": {},
    }

    # 1. Europe PMC searches (abstract + full-text open-access search, no arXiv/ADS/OpenAlex)
    for t in TARGETS:
        kic = t["kic"]
        tic = t["tic"]
        extra = " OR ".join(f'"{n}"' for n in SPECIAL_NAMES.get(kic, []))
        q_str = f'("KIC {kic}" OR "KIC{kic}" OR "TIC {tic}" OR "TIC{tic}"' + (f" OR {extra}" if extra else "") + ")"
        params = urllib.parse.urlencode(
            {"query": q_str, "format": "json", "resultType": "core", "pageSize": "25"}
        )
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?{params}"
        payload, rec = client.fetch(
            url,
            label=f"epmc_KIC{kic}",
            save_relpath=f"bibfb6/raw/lit/epmc_KIC{kic}.json",
        )
        hits = []
        if payload:
            data = json.loads(payload.decode("utf-8", errors="replace"))
            for r in data.get("resultList", {}).get("result", []):
                hits.append(
                    {
                        "title": r.get("title"),
                        "year": r.get("pubYear"),
                        "journal": r.get("journalTitle"),
                        "doi": r.get("doi"),
                        "pmid": r.get("pmid"),
                        "pmcid": r.get("pmcid"),
                        "abstract_snippet": (r.get("abstractText") or "")[:400],
                    }
                )
        out["europepmc"][kic] = {"hit_count": len(hits), "hits": hits}
        print(f"[EPMC] KIC {kic}: {len(hits)} hit(s)")

    # 2. Crossref search per target + key DOI metadata/abstract lookup
    for t in TARGETS:
        kic = t["kic"]
        tic = t["tic"]
        params = urllib.parse.urlencode(
            {"query": f'"KIC {kic}"', "rows": "10", "select": "DOI,title,published,container-title,abstract"}
        )
        url = f"https://api.crossref.org/works?{params}"
        payload, rec = client.fetch(
            url,
            label=f"crossref_search_KIC{kic}",
            save_relpath=f"bibfb6/raw/lit/crossref_KIC{kic}.json",
        )
        items = []
        if payload:
            data = json.loads(payload.decode("utf-8", errors="replace"))
            for it in data.get("message", {}).get("items", []):
                title = (it.get("title") or [""])[0]
                if kic in json.dumps(it):
                    items.append(
                        {
                            "doi": it.get("DOI"),
                            "title": title,
                            "journal": (it.get("container-title") or [""])[0],
                            "abstract": (it.get("abstract") or "")[:500],
                        }
                    )
        out["crossref_search"][kic] = items
        print(f"[Crossref search] KIC {kic}: {len(items)} exact-ID mention(s)")

    for label, doi in KEY_DOIS:
        url = f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}"
        payload, rec = client.fetch(
            url,
            label=f"crossref_doi_{label}",
            save_relpath=f"bibfb6/raw/lit/doi_{label}.json",
        )
        if payload:
            msg = json.loads(payload.decode("utf-8", errors="replace")).get("message", {})
            out["crossref_dois"][label] = {
                "doi": doi,
                "title": (msg.get("title") or [""])[0],
                "year": (msg.get("published", {}).get("date-parts") or [[None]])[0][0],
                "journal": (msg.get("container-title") or [""])[0],
                "abstract": msg.get("abstract"),
            }
            print(f"[Crossref DOI] {label}: OK")

    # 3. Zooniverse Talk public metadata/text search (NO images!)
    zoo_headers = {
        "Accept": "application/vnd.api+json; version=1",
        "Content-Type": "application/json",
    }
    for t in TARGETS:
        kic = t["kic"]
        tic = t["tic"]
        t_hits = {}
        for qtag, qval in [("kic", kic), ("tic", tic)]:
            params = urllib.parse.urlencode({"query": qval, "page_size": "20"})
            url = f"https://talk.zooniverse.org/searches?{params}"
            payload, rec = client.fetch(
                url,
                label=f"zooniverse_talk_{qtag}_{qval}",
                save_relpath=f"bibfb6/raw/zooniverse/talk_{qtag}_{qval}.json",
                headers=zoo_headers,
            )
            parsed_hits = []
            if payload:
                try:
                    data = json.loads(payload.decode("utf-8", errors="replace"))
                    for s in data.get("searches", []):
                        parsed_hits.append(
                            {
                                "type": s.get("type"),
                                "section": s.get("section"),
                                "board_id": s.get("board_id"),
                                "discussion_id": s.get("discussion_id"),
                                "comment_id": s.get("comment_id"),
                                "title": s.get("title"),
                                "body_snippet": (s.get("body") or "")[:300],
                                "created_at": s.get("created_at"),
                            }
                        )
                except Exception as e:
                    parsed_hits = [{"parse_error": str(e)}]
            t_hits[qtag] = {"status": rec.get("status"), "count": len(parsed_hits), "hits": parsed_hits}
            print(f"[Zooniverse Talk] {qtag}={qval}: status={rec.get('status')} hits={len(parsed_hits)}")
        out["zooniverse_talk"][kic] = t_hits

    os.makedirs("bibfb6/parsed", exist_ok=True)
    with open("bibfb6/parsed/lit_and_zooniverse.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved bibfb6/parsed/lit_and_zooniverse.json (total_bytes={client.total_bytes})")


if __name__ == "__main__":
    main()
