"""Fetch only the CDS ReadMe, with no observational file access."""
from pathlib import Path
import requests,hashlib,json,datetime
P=Path('lhs')
src='https://cdsarc.cds.unistra.fr/ftp/J/other/Sci/392.L2348/ReadMe'
def run():
    p=P/'readme.txt'
    if not p.exists():
        r=requests.get(src,timeout=(8,35));r.raise_for_status()
        if len(r.content)>250000 or '1903'not in r.text:raise ValueError('unrecognized documentation')
        p.write_bytes(r.content)
        (P/'source.json').write_text(json.dumps(dict(sha256=hashlib.sha256(r.content).hexdigest(),url=src,utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),sort_keys=True,indent=2)+'\n')
    for s in p.read_text(errors='ignore').splitlines():
        if 'harpn-'in s.lower()or '1903' in s[:50] or 'Science,'in s:print(s[:100])
if __name__=='__main__':run()
