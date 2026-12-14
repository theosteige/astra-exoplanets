import urllib.request
import urllib.parse
import xml.etree.ElementTree as ET

url = "https://vizier.cfa.harvard.edu/viz-bin/votable?-source=I/355/gaiadr3&-out.max=0"
req = urllib.request.Request(url, headers={"User-Agent": "bib560-metadata-audit/1.0"})
with urllib.request.urlopen(req, timeout=30) as resp:
    raw = resp.read()
print("status:", resp.status, "bytes:", len(raw))
root = ET.fromstring(raw)
ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}
tables = root.findall(".//{*}TABLE")
print("tables:", len(tables))
for t in tables:
    fields = t.findall("{*}FIELD")
    desc = t.find("{*}DESCRIPTION")
    print("table name:", t.attrib.get("name"), "fields:", len(fields), "desc:", (desc.text if desc is not None else "")[:100])
    print("sample fields:", [f.attrib.get("name") for f in fields[:15]])
