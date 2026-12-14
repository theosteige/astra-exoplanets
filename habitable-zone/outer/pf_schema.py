"""Only field descriptions and bibliographic information for public PFS data."""
from nv_schema import columns
from pf_inventory import *
def run():
    ids=['J/ApJS/250/29/table1','J/ApJS/250/29/table2','J/ApJS/256/33/table1','J/ApJS/256/33/table4','J/ApJS/256/33/table12','J/MNRAS/496/4330/table1']
    d=F/'schema.jsonl';already={q['path']for q in map(json.loads,d.read_text().splitlines())if q['fields']}if d.exists()else set()
    for k in ids:
        if k in already:continue
        r=columns(k)
        if r.get('status')==429:raise RuntimeError('rate limit')
        with d.open('a')as f:f.write(json.dumps(r,sort_keys=True)+'\n')
        print(k,r.get('status'),','.join(x['field']for x in r['fields'])[:180],flush=True);time.sleep(1.4)
if __name__=='__main__':run()
