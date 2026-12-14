"""K2 prior-access ledger and channel geometry. No photometry is loaded here."""
from pathlib import Path
import csv,sys,re,json,gzip,math
from collections import Counter
import pandas as pd
from twovisit_headers import rows,keep,blob,ROOT,GUARD,CODES,EXCLUDE,PLAN,check
from acquire import A,D,LOCK,product,paths,sample,sha
from block19_catalog import emit
from everest_prefix import url as fc_url
from check_products import address
from pdc import PLAN as PDC
R=ROOT.parent
F=Path('findings/twovisit')
HEADER='85f58370d0f4b1fa384c610912867a94249bbd21d5265e74252691fb52efb3ce'
HISTORY=R/'history.json.gz'
CONTROL={211331236:(5,),211579112:(5,),211916756:(5,),212072539:CODES,212154564:CODES}
def alloc():return {int(r['epic']):r for r in rows(GUARD)}
def allowed():
    d={int(r['epic']):CODES for r in rows(GUARD)if r['primary']=='True'and int(r['center'])not in EXCLUDE}
    assert len(d)==8 and not set(d)&set(CONTROL)
    return {**d,**CONTROL}
def capture():
    raw={};names=[];perm=alloc()
    def save(p):
        names.append(str(p))
        if p.suffix=='.json':raw[str(p)]=p.read_text()
    for p in sorted(A.rglob('*')):
        hit=re.search(r'(?<!\d)(2\d{8})(?!\d)',str(p))
        if hit and int(hit[1])in perm and p.is_file():save(p)
    # Mark only the designated, previously spent visits on calibration stars.
    for e in CONTROL:
        for c in CONTROL[e]:
            for p in (paths(e,c)[0],A/'everest_light'/f'{e}_{c}.npz',A/'pdc'/f'{e}_c{c}.npz'):
                assert p.exists()
                save(p); save(p.with_suffix('.json'))
    keep(HISTORY,gzip.compress(blob(dict(receipts=raw,names=sorted(names))),mtime=0))
def history():
    a=alloc();w=allowed()
    full=json.loads(gzip.decompress(HISTORY.read_bytes()))
    idx={(int(r['epic']),int(r['code'])):r for r in rows(D/'inputs.csv')}
    st={(int(r['epic']),int(r['code'])):r for r in rows(D/'pdc_inputs.csv')}
    src={'everest_light':'everest','everest2':'everest2'}
    ev={k:{(int(v['epic']),int(v['camp'])):v for v in rows(D/t/'receipts.csv')}for k,t in src.items()}
    coherent={(int(r['epic']),int(r['campaign'])):r for r in rows(D/'coherent/products.csv')}
    comp={(int(r['epic']),int(r['campaign'])):r for r in rows(D/'compacts/products.csv')}
    prior={(int(r['epic']),int(r['camp'])):r for r in rows(Path('findings/pdc_triage/everest.csv'))}
    files=[];out=[]
    for name,text in full['receipts'].items():
        obj=json.loads(text);h=Path(name)
        typ=h.parts[1];e,c=obj['epic'],obj['camp'];id0=(e,c)
        role='control' if e in CONTROL else 'discovery' if e in w else 'excluded'
        assert e in a or e in CONTROL
        assert sample()[e].train==(CONTROL[e]if e in CONTROL else CODES)
        assert c in sample()[e].train and c not in sample()[e].test and c in CODES
        if e in a:assert sample()[e].test==(16,)
        if typ=='train':
            p=paths(e,c)[0]; assert obj['lock']==LOCK and obj['mode']=='train'
            assert idx[id0]['sha256']==obj['sha256']and not int(idx[id0]['rows_withheld'])
            assert obj['url']=='https://archive.stsci.edu/hlsps/'+product(e,c)
            key='SFF'
        elif typ in src:
            p=A/typ/f'{e}_{c}.npz'
            assert obj['split']==sha((D/src[typ]/'split.json').read_bytes()) and ev[typ][id0]['sha256']==obj['sha256']
            assert obj['url']==fc_url(e,c);key='FCOR'
        else:
            assert typ=='pdc'
            p=A/'pdc'/f'{e}_c{c}.npz'
            assert obj['lock']==PDC and obj['sha256']==st[id0]['sha256'] and obj['url']==address(e,c,'mast')
            key='status'
        if e in w and key in ('SFF','FCOR'):
            old=(coherent if len(w[e])==2 else comp)[id0]
            assert obj['sha256']==old[key]
        assert p.with_suffix('.json')==h
        files.extend([str(p),name])
        out.append(dict(epic=e,campaign=c,source=typ,kind=key,role=role,release=role!='excluded',receipt=name,file=str(p),
           meta=sha(text.encode()),sha256=obj['sha256'],packed=obj.get('npz',''),url=obj['url'],utc=obj.get('utc',obj.get('time'))))
    # The older EVEREST prefixes used by the first triage are spent by definition.
    for p in set(full['names'])-set(files):
        t=re.fullmatch(r'archive/everest_prefix/(\d{9})_c(5|18)\.fits\.gz',p);assert t,p
        e,c=map(int,t.groups());v=prior[e,c]
        assert e in a and sample()[e].train==CODES and v['url']==fc_url(e,c)
        files.append(p)
        out.append(dict(epic=e,campaign=c,source='everest_prefix',kind='triage',role='supplemental_spent',release=False,
                 receipt='findings/pdc_triage/everest.csv',file=p,meta='',sha256=v['sha256'],packed='',url=v['url'],utc=''))
    assert sorted(files)==full['names']
    assert Counter(v['source']for v in out)==dict(train=39,pdc=39,everest_light=29,everest2=8,everest_prefix=4)
    q=pd.DataFrame(out).sort_values(['epic','campaign','kind'])
    assert len(q[q.release])==69
    assert set(map(tuple,q[q.release][['epic','campaign','kind']].values))=={(e,c,k)for e in w for c in w[e]for k in ('FCOR','SFF','status')}
    return q
def geometry():
    src=check(HEADER);begin=json.loads(PLAN.read_bytes())['utc']
    h={};pairs=[];log=[]
    for a in src:
        e,c=a['epic'],a['campaign'];p=ROOT/'bounded'/f'{e}_{c}.json'
        v=json.loads(p.read_bytes())
        assert v['plan']==HEADER and v['url']in a['urls'] and v['status']in (200,206)
        assert v['start']>begin and v['end']>=v['start']
        assert v['received_compressed']==24576 and v['table_bytes_returned']==0
        assert v['decoded_bytes']==sum(v['header_bytes'])and len(v['header_bytes'])==2
        assert all(z%2880==0 for z in v['header_bytes'])
        assert [j-i+1 for i,j in v['bounds']]==v['shape']and len(v['shape'])==2
        assert v['epic']==e and v['campaign']==c and c in CODES
        h[e,c]=dict(center=a['center'],**v)
        log.append(dict(epic=e,campaign=c,channel=v['channel'],center=a['center'],start=v['start'],end=v['end'],
               compressed=v['received_compressed'],consumed=v['consumed_compressed'],inflated=v['decoded_bytes'],table=v['table_bytes_returned']))
    for (e,c),a in h.items():
        for (k,j),b in h.items():
            if e<=k or c!=j:continue
            gap=lambda x,y:max(0,max(x[0],y[0])-min(x[1],y[1])-1)
            same=a['channel']==b['channel'];peer=a['center']==b['center']
            d=math.hypot(*[gap(i,l)for i,l in zip(a['bounds'],b['bounds'])])if same else float('inf')
            pairs.append(dict(epic=e,peer=k,campaign=c,same_channel=same,same_group=peer,center=a['center'],other=b['center'],gap=d,passes=d>=12.))
    q=pd.DataFrame(pairs).sort_values(['campaign','epic','peer'])
    assert len(h)==26 and len(q)==156 and q.passes.all()
    return pd.DataFrame(log),q
def run():
    v,w=geometry()
    print(v.groupby('campaign').agg(n=('epic','size'),byte=('compressed','sum'),min_header=('inflated','min'),max_header=('inflated','max'),body=('table','sum')))
    print(w.groupby(['same_channel','same_group']).agg(n=('epic','size'),distance=('gap','min')))
    if '--capture'in sys.argv:capture()
    h=history();print(h.groupby(['role','source']).size())
    for name,t in [('footprints.csv',v),('separation.csv',w),('history.csv',h)]:
       emit(R/name,t)
if __name__=='__main__':run()
