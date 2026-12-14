"""Header-only preflight of existing discovery footprints. No time-series accessor."""
from pathlib import Path
import sys,shutil,json,time
from spectators_history import R,ROOT,GUARD,PLAN,CG,NOMINAL,B,check_prior,group
from compacts_headers import rows,sha,blob,keep,SIZE,synthetic,decode,endpoint
from acquire import D,LOCK,sample,session,stamp
import pandas as pd
FLOOR=10*2**30
def roster(freeze):
    if freeze:
        for k in ('field','amplitudes'):
            keep(ROOT/(k+'.csv'),(B/(k+'.csv')).read_bytes())
        keep(ROOT/'static_plan.json',(B/'catalog_plan.json').read_bytes())
        keep(ROOT/'storage.txt',(B/'storage.txt').read_bytes())
    assert sha((ROOT/'nominees.csv').read_bytes())==NOMINAL and sha(GUARD.read_bytes())==CG
    h=check_prior();x=group()
    eligible={int(z['epic'])for z in rows(ROOT/'field.csv')if z['clear']=='True'}
    assert len(rows(ROOT/'field.csv'))==7 and set(int(z['epic'])for z in rows(ROOT/'field.csv'))==set(int(z['epic'])for z in rows(ROOT/'nominees.csv'))
    signed={(int(r['epic']),int(r['code'])):r for r in rows(D/'inputs.csv')}
    allowed=[]
    for e,z in x.items():
        if int(z['center'])not in eligible:continue
        c=int(z['train']);a=sample()[e]
        assert c in (5,6)and a.train==(c,)and a.test==(int(z['test']),)and c not in a.test
        p=h[h.epic.eq(e)&h.campaign.eq(c)&h.source.eq('train')]
        assert len(p)==1 and p.iloc[0].sha256==signed[e,c]['sha256']and not int(signed[e,c]['rows_withheld'])
        assert z['TESS']==z['other_external']=='forbidden'and z['group_admit']=='True'
        urls=endpoint(e,c)
        allowed.append(dict(epic=e,campaign=c,center=int(z['center']),sha256_D=p.iloc[0].sha256,
                 original_utc=p.iloc[0].utc,urls=urls))
    assert len(allowed)==len({q['epic']for q in allowed}) and {q['center']for q in allowed}==eligible
    assert len(allowed)==21 and eligible=={212662489,211836339,212572350,211840719,212464711}
    return sorted(allowed,key=lambda q:(q['center'],q['epic']))
def check(digest=None,freeze=False):
    if not __debug__:raise RuntimeError('Assertions required')
    x=roster(freeze)
    src=['spectators_headers.py','spectators_history.py','interlock_field.py','compacts_headers.py','acquire.py',
         'design/inputs.csv','design/split.json','design/sample.csv',str(R/'history.csv'),str(R/'history.json.gz')]
    src+=[str(ROOT/t)for t in ('members.csv','nominees.csv','field.csv','amplitudes.csv','storage.txt','static_plan.json')]
    src+=[str(D/t/k)for t in ('everest','everest2')for k in ('sample.csv','receipts.csv','split.json')]
    src.extend(['design/interlock/registration.json'])
    assert sha((ROOT/'static_plan.json').read_bytes())=='e86bf24eec9819f31d49f9edeab59a2ac6d867762f21d6b402e9fecb02b897d1'
    s=dict(bounds=SIZE,storage_floor_bytes=FLOOR,
         rule='Only C5 and C6 visits previously used in discovery. Use primary URL, mirror, then original URL. One worker, at least 2.45 seconds apart. Exclude any group whose primary footprint is within 12 pixels of another. Record every pair of spectator footprints in these components separately without using their time series. Exclude incomplete groups. Transfer at most 24576 compressed bytes. Stop inflation exactly at the second FITS header. No table or stamp data decoded. Preserve failures. No return or external observations.',
         inputs={k:sha(Path(k).read_bytes())for k in src},synthetic=synthetic(),targets=x)
    if freeze:keep(PLAN,blob(dict(utc=stamp(),**s)))
    p=json.loads(PLAN.read_bytes());del p['utc']
    assert p==s
    h=sha(PLAN.read_bytes())
    if not freeze:assert digest==h
    print(h,len(x),len({z['center']for z in x}),flush=True)
    return x

def run(digest,pilot=False):
    x=check(digest)
    for a in x[:1]if pilot else x:
        e=a['epic'];c=a['campaign']
        p=ROOT/'bounded'/f'{e}_{c}.json'
        if p.exists():continue
        for i,url in enumerate([*a['urls'],a['urls'][0]]):
            fail=ROOT/'failures'/f'{e}_{c}_{i}.json'
            if fail.exists():continue
            time.sleep((2.45,4.,9.)[i])
            assert shutil.disk_usage('.').free>=FLOOR+5*2**20
            start=stamp();meta=dict(epic=e,campaign=c,url=url,start=start,plan=digest,attempt=i)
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
                meta.update(error=type(exc).__name__,detail=str(exc)[:90],line=exc.__traceback__.tb_lineno,end=stamp())
                keep(fail,blob(meta));print('header unavailable',e,i,type(exc).__name__,str(exc)[:70],flush=True)
                continue
            meta['end']=stamp();keep(p,blob(meta));print(e,c,meta['bounds'],meta['header_bytes'],flush=True)
            break
        if not p.exists():print('unavailable group',a['center'],flush=True)

def geometry(digest):
    src=check(digest)
    h={};miss=set();index=[]
    for a in src:
        e=a['epic'];c=a['campaign'];p=ROOT/'bounded'/f'{e}_{c}.json'
        if not p.exists():
            assert all((ROOT/'failures'/f'{e}_{c}_{k}.json').exists()for k in range(3))
            miss.add(a['center']);continue
        d=json.loads(p.read_bytes())
        assert d['plan']==digest and d['url']in a['urls']and d['epic']==e and d['campaign']==c
        assert d['received_compressed']==SIZE and 0<d['consumed_compressed']<=SIZE
        assert d['table_bytes_returned']==0 and d['decoded_bytes']==sum(d['header_bytes'])and len(d['header_bytes'])==2
        assert all(b%2880==0 for b in d['header_bytes']) and d['decoded_bytes']<=2*24*2880
        assert [b-a0+1 for a0,b in d['bounds']]==d['shape']and len(d['shape'])==2
        assert d['start']>json.loads(PLAN.read_bytes())['utc'] and d['start']<d['end']
        h[e]=dict(center=a['center'],**d)
    ids=sorted(h)
    for j,e in enumerate(ids):
        a=h[e]
        for u in ids[:j]:
            b=h[u]
            if a['campaign']!=b['campaign']:continue
            # Catalog every pair, including separated detector channels.
            same=a['channel']==b['channel']
            def gap(m,n):return max(0,max(m[0],n[0])-min(m[1],n[1])-1)
            dx,dy=[gap(i,k)for i,k in zip(a['bounds'],b['bounds'])]
            pix=(dx*dx+dy*dy)**.5 if same else float('inf')
            primary=e==a['center']or u==b['center']
            if primary and pix<12.:miss.update((a['center'],b['center']))
            index.append(dict(epic=e,peer=u,campaign=a['campaign'],same_group=a['center']==b['center'],same_channel=same,
                center=a['center'],other=b['center'],primary=primary,exterior_pixels=pix,separate=pix>=12.))
    return h,pd.DataFrame(index),miss
if __name__=='__main__':
    if sys.argv[1]=='--freeze':check(freeze=True)
    elif sys.argv[1]=='--headers':run(sys.argv[2],'--pilot'in sys.argv)
    elif sys.argv[1]=='--geometry':
        h,g,m=geometry(sys.argv[2]);print(len(h),len(g),'min primary',g[g.primary].exterior_pixels.min(),'min spectator',g[~g.primary].exterior_pixels.min(),'veto',sorted(m))
    else:check(sys.argv[1])
