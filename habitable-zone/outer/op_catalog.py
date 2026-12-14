"""Static VizieR catalog counts and dictionaries for matching prior GJ 411 optical archives."""
from op_register import *
import xm_counts
from dt_tables import fields
PATHS=['J/A+A/625/A17/table2','J/AJ/163/218/table1','J/A+A/643/A112/tabled3','J/A+A/674/A110/tablec2','J/A+A/700/A222/table2']
def get_tables():
    if (A/'time_lock.json').exists():raise ValueError('sealed')
    if not (A/'catalogs.csv').exists():
        xm_counts.XM=A;xm_counts.query('catalogs',[p.rsplit('/',1)[0] for p in PATHS])
    f=A/'fields.jsonl';p=A/'dictionary.csv'
    seen={r['path']for r in map(json.loads,f.read_text().splitlines())}if f.exists()else set()
    names=set(r['path']for r in read(A/'catalogs.csv'))
    for name in PATHS:
        if name not in names:raise ValueError(name)
        if name in seen:continue
        z=fields(name)
        with f.open('a')as h:h.write(json.dumps(z,sort_keys=True)+'\n')
        print(z['path'],len(z['fields']),[r['key']for r in z['fields']][:18],flush=True);time.sleep(1.8)
    a=[e for z in map(json.loads,f.read_text().splitlines())for e in z['fields']]
    if a and not p.exists():write(p,a)
if __name__=='__main__':get_tables()
