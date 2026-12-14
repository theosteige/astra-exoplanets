"""Fetch catalog-level VizieR descriptions at the public mirror, never VizieR-3 or rows."""
from nv_viz import table_rows
from xm_reg import *
BASE='https://vizier.cfa.harvard.edu/viz-bin/VizieR-2'
def sample():
    ignore=['J/AJ/168/67','J/AJ/162/82','J/AJ/169/246','J/AJ/160/192','J/A+A/707/A238','J/ApJ/931/L15']
    return sorted({k['table_name'].rsplit('/',1)[0] for k in read(XM/'reg_opt.csv.gz')}-set(ignore))
def query(tag,desired):
    seen={}
    for log in [Path(p)/'viz.jsonl' for p in ['north','quiet','pfs']]:
        if not log.exists():continue
        for z in map(json.loads,log.read_text().splitlines()):
            if z.get('status')!=200:continue
            for k in z['tables']:
                key=k['path'].rsplit('/',1)[0]
                if key in desired:seen[key]=dict(z,catalog=key,origin=str(log))
    dest=XM/(tag+'.jsonl')
    used={q['catalog']for q in map(json.loads,dest.read_text().splitlines())}if dest.exists()else set()
    for key in desired:
        if key in used:continue
        if key in seen:r=seen[key]
        else:
            if not re.fullmatch(r'J/[a-zA-Z+]+/(?:Sci/)?[a-zA-Z0-9.]+(?:/[A-Za-z0-9.]+)?',key):raise ValueError(key)
            m,b=get(BASE,{'-source':key},35)
            if m.get('status')==429:raise RuntimeError('cooldown')
            z=table_rows(b)if m.get('status')==200 else []
            r=dict(m,catalog=key,tables=z,origin='direct')
        with dest.open('a')as f:f.write(json.dumps(r,sort_keys=True)+'\n')
        print(key,r['origin'],r.get('status',r.get('error')),[(q['path'].rsplit('/',1)[-1],q['n'])for q in r['tables']if q['rv']],flush=True)
        if key not in seen:time.sleep(1.6)
    out=[]
    for z in map(json.loads,dest.read_text().splitlines()):
        for k in z['tables']:
            if k['path'].rsplit('/',1)[0]==z['catalog']:out.append(dict(catalog=z['catalog'],**k))
    if out:write(XM/(tag+'.csv'),out)
if __name__=='__main__':query('catalogs',sample())
