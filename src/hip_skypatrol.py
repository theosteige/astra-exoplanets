"""Sky Patrol V3 public API. Cache only verified positive responses with exact URL and digest."""
import numpy as np, pandas as pd, json,hashlib,datetime,requests,sys
from pathlib import Path
ROOT='https://asassn-v3.ifa.hawaii.edu/v3/'
LOC=Path('data/hip8152/skypatrol')
LOC.mkdir(exist_ok=True,parents=True)
DEST=Path('results/hip8152/skypatrol')
DEST.mkdir(exist_ok=True,parents=True)
SOURCE='5140454049422547200'
def get(path,key,release=None,**p):
    endpoint=ROOT+(('r/'+release+'/') if release else '')+path
    f=LOC/(key+'.json')
    if f.exists():
        a=json.loads(f.read_bytes())
        meta=json.loads(f.with_suffix('.meta').read_bytes())
        assert hashlib.sha256(f.read_bytes()).hexdigest()==meta['sha256']
        return a
    r=requests.get(endpoint,params=p,timeout=(15,80))
    print(key,r.status_code,len(r.content),r.headers.get('Content-Type'),flush=True)
    if not r.ok:
        print(r.text[:560])
        r.raise_for_status()
    a=r.json()
    f.write_bytes(r.content)
    meta=dict(url=r.url,sha256=hashlib.sha256(r.content).hexdigest(),
              retrieved_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    f.with_suffix('.meta').write_text(json.dumps(meta,indent=2))
    return a
def query():
    a=get('stars/gaia/dr4/'+SOURCE,'matching')
    assert str(a['source_id'])==SOURCE and len(a['matches'])==1
    name=str(a['matches'][0]['star_id'])
    return 'stars/'+name
if __name__=='__main__':
    if 'id' in sys.argv:
        print(str(get('stars/gaia/dr4/'+SOURCE,'matching'))[:1050])
    if 'info' in sys.argv:
        print(str(get('release','release'))[:660])
    for k,path in [('gaia','/gaia'), ('epoch','/gaia/photometry'), ('star',''),('lc','/lc'),('xp','/gaia/xp-epochs')]:
        if k in sys.argv:
            params={'lc':dict(format='json'),'xp':dict(calibrated=1)}.get(k,{})
            a=get(query()+path,k,**params)
            print(list(a)[:50],str(a)[:328])


def ffis():
    a=get('tess/cone','tessmatch',ra=26.2092533,dec=-18.4013844,radius=10)
    assert len(a['sources'])==1
    ref=a['sources'][0]
    assert abs(ref['pmra']+87)<.5 and abs(ref['pmdec']+110.7)<.5
    x=get('tess/sources/'+ref['source_id']+'/lc','ffis',release=None,format='json',quality='all')
    assert a['release_id']==x['release_id']
    return x
if __name__=='__main__' and 'tess' in sys.argv:
    a=ffis();print(list(a)[:25],str(a)[:300])

def ffcontrols():
    """Small comparison set chosen by the original sector 3 list order and footprint."""
    import time
    meta=pd.read_csv(DEST.parent/'comparison_3.csv')
    a=get('tess/cone','tessmatch',ra=26.2092533,dec=-18.4013844,radius=10)
    keep=a['sources'][0]; version=a['release_id']
    (LOC/'ctl').mkdir(exist_ok=True)
    chosen=[]
    for ra0 in meta.head(12).itertuples():
        label='ctl/'+str(ra0.tic)
        if not (LOC/(label+'_cone.json')).is_file():time.sleep(2.4) # anonymous API rate limit
        v=get('tess/cone',label+'_cone',ra=ra0.ra,dec=ra0.dec,radius=10)
        assert v['release_id']==version
        if not v['sources']:continue
        star=v['sources'][0]
        if star['sep_arcsec']>5. or abs(star['mags']['T_est']-ra0.tmag)>.45:continue
        want=sorted(set(q['sector'] for q in star['footprints'] if q['key'] in
                              [p['key'] for p in keep['footprints']] and q['state']=='released'))
        if not 3 in want:continue
        if not (LOC/(label+'_ffis.json')).is_file():time.sleep(2.4)
        x=get('tess/sources/'+star['source_id']+'/lc',label+'_ffis',format='json',quality='all',sectors=','.join(map(str,want)),diagnostics=0)
        assert x['release_id']==version
        selected=dict(tic=ra0.tic,tmag=ra0.tmag,sep=ra0.sep,
                      id=star['source_id'],match=star['sep_arcsec'],sectors=','.join(map(str,want)),n=x['n_rows'])
        chosen.append(selected)
        pd.DataFrame(chosen).to_csv(DEST/'ffcontrols.csv',index=False)
    return chosen
if __name__=='__main__' and 'controls' in sys.argv:
    print(len(ffcontrols()))
