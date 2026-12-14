"""Metadata transport after a storage pause. No scientific setting changes."""
from pathlib import Path
import shutil,time,json,sys,gzip
from tiny import URL,FIELDS,P,sha,session,stamp,pin
from interlock_field import raw
from compacts_headers import keep,blob
import pandas as pd
RULE=P/'storage.json'
ACCEPT='8393ddcfcc7511c2b034ea0affa3e9942c26f3cc0f55e495a633270681ee2e72'
def capacity():
    if not shutil.disk_usage('.').free>10.*2**30+5*2**20:raise SystemExit('storage pause')
def run():
    capacity()
    assert sha((P/'accepted.csv').read_bytes())==ACCEPT
    if not RULE.exists():
        keep(RULE,blob(dict(utc=stamp(),authority='Parent instruction 2026-12-14 12:41:45 UTC',reason='Storage-only change from 11.5 GiB for new small files to 10 GiB for new work under 100 MB. Earlier scientific locks unchanged. Same URL, field radius, requested columns, primary roster and maximum rows. One stream, at least 2.25 s apart. Preserve failed responses separately.',original=sha((P/'tiny.py').read_bytes()),resume=sha(Path(__file__).read_bytes()),roster=ACCEPT)))
    assert sha(Path(__file__).read_bytes())==json.loads(RULE.read_bytes())['resume']
    x=pd.read_csv(P/'accepted.csv',dtype={'epic':str,'Gaia':str,'tid':str})
    g=x[x.group_admit&x.primary].copy().reset_index(drop=True)
    order=pd.read_csv(P/'prospective.csv',dtype={'epic':str})
    assert len(g)==56 and set(g.epic)==set(order.epic)
    for r in g.set_index('epic').loc[order.epic].reset_index().itertuples():
        for tag,(tab,cols)in FIELDS.items():
            p=P/f'fields/{tag}_{r.epic}.tsv.gz'
            if p.exists():
                try:raw(P/'fields',tag,r.epic);continue
                except AssertionError:
                    assert b'QUERY_STATUS=ERROR'in gzip.decompress(p.read_bytes())
                    p=p.parent/'recovered'/p.name
            params={'-source':tab,'-out.max':'6000','-out':','.join(cols.split()),'-c':'%.9f %+.9f'%(r.ra16,r.dec16),'-c.rs':'430'}
            for attempt in range(4):
                time.sleep(2.35+attempt*4.);capacity()
                try:
                    h=session().get(URL,params=params,timeout=(9,55));h.raise_for_status();data=h.content
                    if b'#ERROR'in data or b'QUERY_STATUS=ERROR'in data or b'#RESOURCE'not in data:raise ValueError('VizieR metadata failure')
                except Exception as e:
                    print(r.epic,tag,attempt,type(e).__name__,str(e)[:95],flush=True)
                    continue
                capacity()
                keep(p,gzip.compress(data,mtime=0))
                keep(p.with_suffix('.json'),blob(dict(url=URL,params=params,utc=stamp(),sha256=sha(data),size=len(data))))
                print(r.epic,tag,len(raw(P/'fields',tag,r.epic)),flush=True)
                break
if __name__=='__main__':run()
