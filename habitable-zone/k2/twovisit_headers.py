"""Locally registered, previous C5+C18 discovery stamps only, header bounds only."""
from pathlib import Path
import shutil,sys,time,json,io
import pandas as pd
from acquire import LOCK,D,sha,session,stamp,sample,paths
from compacts_headers import rows,keep,blob,SIZE,synthetic,decode
ROOT=D/'twovisit'/'footprints'
GUARD=ROOT/'members.csv'
PLAN=ROOT/'plan.json'
CODES=(5,18)
EXCLUDE={211946907,211680914,212094211}
FLOOR=10*2**30
def endpoint(e,c):
    if c not in CODES or sample()[e].train!=CODES or sample()[e].test!=(16,):
        raise ValueError('Outside the registered pair')
    x=str(e)
    tail=f'target_pixel_files/c{c}/{x[:4]}00000/{x[4:6]}000/ktwo{e}-c{c:02d}_lpd-targ.fits.gz'
    return ['https://archive.stsci.edu/missions/k2/'+tail,'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/'+tail]
def roster(freeze):
    if freeze:
        for s,t in [('accepted.csv','members.csv'),('field11.csv','static.csv'),('eleven.csv','nominees.csv')]:
            keep(ROOT/t,(Path('tmp/twovisit')/s).read_bytes())
    assert sha((ROOT/'nominees.csv').read_bytes())=='e2a2d53ff015f81b1f29f9e03b16fd645d754679445ae7a35f8a0c5eccf2935f'
    stars={int(z['epic'])for z in rows(ROOT/'nominees.csv')}
    veto={int(z['epic'])for z in rows(ROOT/'static.csv')if z['clear']!='True'}
    assert veto==EXCLUDE and stars=={int(z['epic'])for z in rows(ROOT/'static.csv')}
    x=[r for r in rows(GUARD) if int(r['center'])in stars-veto]
    assert len(x)==13 and len({v['epic']for v in x})==13 and len({v['center']for v in x})==8
    assert all(r['train']=='5 18'and r['test']=='16'and r['TESS']=='forbidden'and r['group_admit']=='True'for r in x)
    signed={(int(r['epic']),int(r['code'])):r for r in rows(D/'inputs.csv')}
    if freeze:
        saved={}
        for r in x:
            for c in CODES:
                e=int(r['epic']);p,s=paths(e,c)
                saved[f'{e}_{c}']=json.loads(s.read_bytes())
        keep(ROOT/'spent.json',blob(saved))
    past=json.loads((ROOT/'spent.json').read_bytes())
    assert set(past)=={f"{r['epic']}_{c}"for r in x for c in CODES}
    out=[]
    for r in x:
        e=int(r['epic']);p=sample()[e]
        for c in CODES:
            q=past[f'{e}_{c}']
            assert p.train==CODES and p.test==(16,)and c not in p.test
            assert q['epic']==e and q['camp']==c and q['mode']=='train'and q['lock']==LOCK
            assert q['sha256']==signed[e,c]['sha256']and int(signed[e,c]['rows_withheld'])==0
            out.append(dict(epic=e,campaign=c,center=int(r['center']),sha256_D=q['sha256'],original_utc=q['time'],urls=endpoint(e,c)))
    assert len(out)==26
    return out
def check(digest=None,freeze=False):
    if not __debug__:raise RuntimeError('Assertions required')
    x=roster(freeze)
    src=['twovisit_headers.py','compacts_headers.py','acquire.py','design/inputs.csv','design/split.json','design/sample.csv']
    src+=[str(ROOT/t)for t in ('members.csv','nominees.csv','static.csv','spent.json')]
    s=dict(bounds=SIZE,storage_floor_bytes=FLOOR,rule='The previous C5 and C18 discoveries of 8 primaries and 5 same-role field members. Stop at second header. Never decode any flux or table field. No C16, other campaign or external observation. Save failed attempts.',inputs={k:sha(Path(k).read_bytes())for k in src},synthetic=synthetic(),targets=x)
    if freeze:keep(PLAN,blob(dict(utc=stamp(),**s)))
    p=json.loads(PLAN.read_bytes());del p['utc']
    assert p==s
    h=sha(PLAN.read_bytes())
    if not freeze:assert digest==h
    print(h,len(x),flush=True)
    return x
def run(digest,pilot):
    x=check(digest)
    for a in x[:1]if pilot else x:
        e=a['epic'];c=a['campaign']
        p=ROOT/'bounded'/f'{e}_{c}.json'
        if p.exists():continue
        for i,url in enumerate(a['urls']):
            proof=ROOT/'failures'/f'{e}_{c}_{i}.json'
            if proof.exists():continue
            assert shutil.disk_usage('.').free>=FLOOR+1000000
            time.sleep(1.85)
            start=stamp();meta=dict(epic=e,campaign=c,url=url,start=start,plan=digest)
            try:
                with session().get(url,headers={'Range':f'bytes=0-{SIZE-1}','Accept-Encoding':'identity'},stream=True,timeout=(8,40),allow_redirects=False)as response:
                    meta['status']=response.status_code
                    assert response.status_code in (200,206)
                    assert response.headers.get('Content-Encoding','identity').lower()=='identity'
                    if response.status_code==206:assert response.headers['Content-Range'].startswith('bytes 0-')
                    raw=response.raw.read(SIZE,decode_content=False)
                assert len(raw)==SIZE
                meta['compressed_sha256']=sha(raw)
                meta.update(decode(raw,e,c))
            except Exception as exc:
                meta.update(error=type(exc).__name__,detail=str(exc)[:90],line=exc.__traceback__.tb_lineno)
                keep(proof,blob(meta));print('header unavailable',e,i,type(exc).__name__,str(exc)[:70],flush=True)
                continue
            meta['end']=stamp();keep(p,blob(meta));print(e,c,meta['bounds'],meta['header_bytes'],flush=True)
            break
        if not p.exists():raise RuntimeError('Stop on metadata failure')
if __name__=='__main__':
    if sys.argv[1]=='--freeze':check(freeze=True)
    elif sys.argv[1]=='--headers':run(sys.argv[2],'--pilot'in sys.argv)
    else:check(sys.argv[1])
