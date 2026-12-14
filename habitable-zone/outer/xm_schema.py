"""Inspect public VizieR catalog definitions only. No rows or dates selected."""
from xm_reg import *
from nv_schema import columns
def run():
    rows=read(XM/'stars.csv')
    paths={r['catalog']for r in rows if int(r['rows'])>=60}
    paths.update(['J/other/Sci/382.1031/tables2','J/A+A/666/A155/tableb2','J/A+A/666/A155/tableb3'])
    old={}
    for fn in ['north/schema.jsonl','quiet/schema.jsonl','pfs/schema.jsonl']:
        if not Path(fn).exists():continue
        for t in map(json.loads,Path(fn).read_text().splitlines()):
            if t.get('fields'):old[t['path']]=dict(t,origin=fn)
    f=XM/'schema.jsonl'
    seen={x['path'] for x in map(json.loads,f.read_text().splitlines())}if f.exists()else set()
    for v in sorted(paths):
        if v in seen:continue
        if v in old:r=old[v]
        else:
            r=dict(columns(v),origin='direct')
            if r.get('status')==429:raise RuntimeError('rate limit')
        with f.open('a')as out:out.write(json.dumps(r,sort_keys=True)+'\n')
        print(v,r.get('status'),[z['field']for z in r['fields']],flush=True)
        if v not in old:time.sleep(1.75)
if __name__=='__main__':run()
