"""Publication tables and field definitions only, no GAPS dates or measurements."""
from nv_base import *
from dt_tables import fields
import xm_counts
G=Path('gaps')
def static():
    if (G/'time_lock.json').exists():raise ValueError('prior registration')
    cat=G/'catalogs.csv';index=G/'fields.jsonl';d=G/'dictionary.csv'
    if not cat.exists():
        xm_counts.XM=G;xm_counts.query('catalogs',['J/A+A/677/A122'])
    if cat.exists():
        known={x['path']for x in map(json.loads,index.read_text().splitlines())}if index.exists()else set()
        for a in read(cat):
            if a['path']in known or a['rv']!='1':continue
            row=fields(a['path'])
            with index.open('a')as f:f.write(json.dumps(row,sort_keys=True)+'\n')
            print(a['path'],a['n'],[x['key']for x in row['fields']][:18],flush=True);time.sleep(1.8)
        if index.exists()and not d.exists():write(d,[c for r in map(json.loads,index.read_text().splitlines())for c in r['fields']])
if __name__=='__main__':static()
