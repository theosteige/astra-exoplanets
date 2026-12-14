from pathlib import Path
import numpy as np,pandas as pd
import shutil,time,sys,json,io,gzip
from acquire import session,sha,stamp
from nearby_catalog import pin
P=Path('tmp/interlock')
ONLINE='--fetch'in sys.argv
FIELDS={
    'gaia':('I/355/gaiadr3','Source RA_ICRS DE_ICRS Plx e_Plx pmRA pmDE Gmag BP-RP RUWE IPDfmp NSS VarFlag'),
    'vsx':('B/vsx/vsx','Name RAJ2000 DEJ2000 Type max min')
}

URL='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def getone(tag,r,online=ONLINE):
    tab,cols=FIELDS[tag]
    params={'-source':tab,'-out.max':'6000','-out':','.join(cols.split()),'-c':'%.9f %+.9f'%(r.ra16,r.dec16),'-c.rs':'430'}
    p=P/f'fields/{tag}_{r.epic}.tsv.gz';m=p.with_suffix('.json')
    if m.exists():
        q=json.loads(m.read_text())
        data=gzip.decompress(p.read_bytes())
        assert q['sha256']==sha(data) and q['params']==params and q['url']==URL
    elif online:
        assert shutil.disk_usage('.').free>=11.5*2**30+5*2**20
        x=session().get(URL,params=params,timeout=(9,55))
        x.raise_for_status();data=x.content
        assert b'#ERROR'not in data and b'#RESOURCE'in data
        if '--pilot'in sys.argv:print(data.decode('utf-8-sig')[:2300])
        pin(p,gzip.compress(data,mtime=0));pin(m,(json.dumps(dict(url=URL,params=params,utc=stamp(),sha256=sha(data),size=len(data)),indent=2)+'\n').encode())
        time.sleep(2.3)
    else:raise ValueError('Catalog not staged')
    rows=[l for l in data.decode('utf-8-sig').splitlines() if l and not l.startswith('#')]
    if not rows:
        assert tag=='vsx'
        return pd.DataFrame(columns=cols.split())
    assert rows[0].strip().split('\t')==cols.split(),rows[0]
    assert len(rows)<6003 and rows[2].startswith('-')
    return pd.DataFrame([list(map(str.strip,l.split('\t')))for l in rows[3:]],columns=cols.split())
def main():
    x=pd.read_csv(P/'accepted.csv',dtype={'epic':str,'Gaia':str,'tid':str})
    g=x[x.group_admit&x.primary].copy().reset_index(drop=True)
    assert len(g)==56
    assert sha((P/'accepted.csv').read_bytes())=='8393ddcfcc7511c2b034ea0affa3e9942c26f3cc0f55e495a633270681ee2e72'
    order=pd.read_csv(P/'prospective.csv',dtype={'epic':str})
    assert set(g.epic)==set(order.epic)
    g=g.set_index('epic').loc[order.epic].reset_index()
    for r in g.itertuples():
        for tag in FIELDS:
            try:c=getone(tag,r)
            except Exception as e:
                print(r.epic,tag,type(e).__name__,str(e)[:300],flush=True)
                time.sleep(6.)
                continue
            print(r.epic,tag,len(c),flush=True)
        if '--pilot'in sys.argv:break
if __name__=='__main__':main()
