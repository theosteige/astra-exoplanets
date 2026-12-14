"""Select public catalog descriptions only. No archive exposure IDs or times."""
from xr_static import *
from dt_tables import fields
import xm_counts
def run():
    available()
    if not (XR/'catalogs.csv').exists():
        xm_counts.XM=XR;xm_counts.query('catalogs',['J/A+A/639/A50','J/A+A/678/A90'])
    p=XR/'schema.jsonl'
    seen={r['path']for r in map(json.loads,p.read_text().splitlines())}if p.exists()else set()
    for t in read(XR/'catalogs.csv'):
        if t['rv']!='1' or not (t['path'].endswith('/hd99492')or t['catalog']=='J/A+A/639/A50'):continue
        if t['path']in seen:continue
        available();r=fields(t['path'])
        print(t['path'],t['n'],[z['key']for z in r['fields']],flush=True)
        with p.open('a')as f:f.write(json.dumps(r,sort_keys=True)+'\n')
        time.sleep(2.)
    f=XR/'dictionary.csv'
    if not f.exists()and p.exists():
        rows=[u for v in map(json.loads,p.read_text().splitlines())for u in v['fields']]
        if rows:write(f,rows)
if __name__=='__main__':run()
