"""Inventory K2 products by MAST metadata and Kepler GO target lists.

Do not retrieve file URLs found in the observation or product inventory.
"""
import csv
import hashlib
import io
import json
from pathlib import Path

import requests

OUT = Path("findings/secondary/211904757/reduction")
CACHE = Path("tmp/metadata757")
URL = "https://mast.stsci.edu/api/v0/invoke"
EPIC = "211904757"
SESSION = requests.Session()
Q = [("Mast.Caom.Cone", {"ra": 130.1467108, "dec": 18.7964923, "radius": .002}),
     ("Mast.Caom.Filtered", {"columns": "obsid,obs_collection,obs_id,target_name,t_exptime,provenance_name,sequence_number,dataproduct_type",
           "filters": [{"paramName": "target_name", "values": ["211904757", "EPIC 211904757", "ktwo211904757", "EPIC211904757"]}]})]


def read(name, url, parameters=None):
    cache = CACHE / name
    req = requests.Request("GET", url, params=parameters).prepare()
    if not cache.exists():
        response = SESSION.get(url, params=parameters, timeout=(12, 100))
        response.raise_for_status()
        cache.write_bytes(response.content)
    data = cache.read_bytes()
    return data, {"query": req.url, "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}


def mast(file, service, parameters):
    request = dict(service=service, params=parameters, format="json", pagesize=500, page=1)
    data, info = read(file, URL, {"request": json.dumps(request)})
    obj = json.loads(data)
    if obj["status"] != "COMPLETE" or len(obj["data"]) >= 500:
        raise RuntimeError("incomplete metadata")
    return obj["data"], info


def inventory():
    CACHE.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(exist_ok=True)
    report = {"GO": {}, "POLAR": {}, "observations": {}, "products": {}}
    for c in (5, 16, 18):
        link = f"https://keplergo.github.io/KeplerScienceWebsite/data/campaigns/c{c}/K2Campaign{c}targets.csv"
        data, rec = read(f"c{c}.csv", link)
        matches = [r for r in csv.reader(io.StringIO(data.decode())) if r and r[0].strip() == EPIC]
        if len(matches) != 1:
            raise RuntimeError("ambiguous cadence assignment")
        report["GO"][str(c)] = dict(rec, programs=matches[0][-1].strip().split("|"))
    for which in ("pl", "eb"):
        url = f"https://archive.stsci.edu/hlsps/polar/hlsp_polar_k2_catalog_all_kepler_v1_{which}-cand.csv"
        data, rec = read(which + ".csv", url)
        rows = [r for r in csv.reader(io.StringIO(data.decode())) if r and r[0].strip().isdigit()]
        if len(rows) < 100:
            raise RuntimeError("incomplete published catalog")
        report["POLAR"][which] = dict(rec, catalog_rows=len(rows), epic_matches=sum(r[0].strip() == EPIC for r in rows))
    for i, (service, params) in enumerate(Q):
        data, rec = mast("q" + str(i) + ".json", service, params)
        subset = [r for r in data if EPIC in str(r.get("obs_id", ""))]
        if i == 0:
            ids = [str(r["obsid"]) for r in subset]
        desc = [{k: r[k] for k in ("obsid", "target_name", "obs_id", "sequence_number",
                                     "dataproduct_type", "t_exptime", "provenance_name")} for r in subset]
        report["observations"][service] = dict(rec, target_rows=desc)
    products, rec = mast("products.json", "Mast.Caom.Products", {"obsid": ",".join(ids)})
    fields = ["obsID", "productFilename", "description", "dataURI"]
    report["products"] = dict(rec, records=[{k: p.get(k) for k in fields} for p in products])
    return json.dumps(report, indent=2) + "\n"


if __name__ == "__main__":
    result = inventory()
    output = OUT / "archive_inventory.json"
    if output.exists() and output.read_text() != result:
        output = CACHE / "updated_inventory.json"
    output.write_text(result)
    print(output, hashlib.sha256(result.encode()).hexdigest())
