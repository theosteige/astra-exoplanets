"""Alternate VizieR transport. No observation or catalog parameter changes."""
from pathlib import Path
import shutil,time,json,sys,gzip
from tiny import URL,FIELDS,P,sha,session,stamp,pin
from resume import ACCEPT,capacity
from interlock_field import raw
from compacts_headers import keep,blob
import pandas as pd
IDIA='https://vizier.idia.ac.za/viz-bin/asu-tsv'
MIRRORS=[IDIA,URL,IDIA,URL]
RULE=P/'transport_idia.json'
def run():
    capacity()
    assert sha((P/'accepted.csv').read_bytes())==ACCEPT
    h=sha(Path(__file__).read_bytes())
    if not RULE.exists():
        keep(RULE,blob(dict(utc=stamp(),reason='The CDS primary mirror returned the same HTTP 404 for two queries. Switch to its listed IDIA mirror at https://vizier.cds.unistra.fr/ and keep CfA fallback. Single worker using same catalog, center, radius and columns. 2.35 s minimum delay. No changes to the assigned positions or observations.',previous_attempt=sha((P/'transport.json').read_bytes()),code=h,original=sha((P/'tiny.py').read_bytes()),resume=sha((P/'resume.py').read_bytes()),storage=sha((P/'storage.json').read_bytes()),mirror_order=MIRRORS,roster=ACCEPT,previous={str(k):sha(k.read_bytes()) for k in sorted((P/'fields').rglob('*.json'))})))
    data=json.loads(RULE.read_bytes());assert h==data['code']
    for k,v in data['previous'].items():assert sha(Path(k).read_bytes())==v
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
            for attempt,url in enumerate(MIRRORS):
                failure=P/f'fields/failures/idia_{tag}_{r.epic}_{attempt}.json'
                if failure.is_file():continue
                if attempt==0 and len(list((P/'fields/failures').glob('idia_*_0.json')))>=4 and not any([json.loads(x.read_bytes()).get('url')==IDIA for x in (P/'fields').glob('*.json')]):continue
                if attempt==2 and len(list((P/'fields/failures').glob('idia_*_0.json')))>=4:continue
                time.sleep(2.35+attempt*3.);capacity()
                rec=dict(epic=r.epic,tag=tag,url=url,params=params,start=stamp())
                try:
                    h=session().get(url,params=params,timeout=(10,30),allow_redirects=False);rec.update(status=h.status_code)
                    data=h.content;rec.update(sha256=sha(data),size=len(data))
                    if h.status_code!=200 or b'#ERROR'in data or b'QUERY_STATUS=ERROR'in data or b'#RESOURCE'not in data:raise ValueError('VizieR metadata failure')
                    lines=[l for l in data.decode('utf-8-sig').splitlines() if l and not l.startswith('#')]
                    if lines and lines[0].strip().split('\t')!=cols.split():raise ValueError('VizieR header mismatch')
                    if not lines and tag=='gaia':raise ValueError('Missing Gaia table')
                except Exception as e:
                    rec.update(error=type(e).__name__,detail=str(e)[:95],end=stamp())
                    keep(failure,blob(rec))
                    print(r.epic,tag,attempt,type(e).__name__,str(e)[:95],flush=True)
                    continue
                capacity()
                keep(p,gzip.compress(data,mtime=0))
                keep(p.with_suffix('.json'),blob(dict(url=url,params=params,utc=stamp(),sha256=sha(data),size=len(data))))
                print(r.epic,tag,len(raw(P/'fields',tag,r.epic)),url,flush=True)
                break
if __name__=='__main__':run()
