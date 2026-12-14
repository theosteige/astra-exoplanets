"""Audit all spent discovery products in a sky group, including excluded directions."""
from pathlib import Path
import csv,sys,json,re,gzip
from collections import Counter
from compacts_headers import ROOT,GUARD,PLAN,CG,rows,sha,blob,keep,check,sample
from acquire import LOCK,product,paths,D,A
from block19_catalog import emit
from everest_prefix import url as fc_url
from check_products import address
import pandas as pd
HASH='2fb72de491bf1f2a48aaf2f63037be94d35caed6cce01f5e252f6ff0d4c3b2de'
ADDENDUM='569f33a5f0a70087bb0d7949c2a25e074735721b10117efd145cd2873ef82e5c'
R=ROOT.parent
F=Path('findings/compacts')
SAVED=R/'history.json.gz'
def group():
    assert sha(GUARD.read_bytes())==CG
    return {int(v['epic']):v for v in rows(GUARD)if v['group_clear']=='True'}
def capture():
    x=group()
    # Only file labels and exact previous receipts. No photometric bytes.
    data={};extra=[]
    for p in sorted(A.rglob('*')):
        q=re.search(r'(?<!\d)(2\d{8})(?!\d)',str(p))
        if not q or int(q[1])not in x:continue
        if p.parts[1]=='compacts':continue
        if p.is_file():
            extra.append(str(p))
            if p.suffix=='.json':data[str(p)]=p.read_text()
    body=blob(dict(receipts=data,names=extra))
    keep(SAVED,gzip.compress(body,mtime=0))
def check_prior():
    q=json.loads(gzip.decompress(SAVED.read_bytes()))
    x=group();idx={(int(v['epic']),int(v['code'])):v for v in rows(D/'inputs.csv')}
    a={'everest_light':'everest','everest2':'everest2'}
    ev={k:{(int(r['epic']),int(r['camp'])):r for r in rows(D/t/'receipts.csv')}for k,t in a.items()}
    permitted=[];out=[]
    for p,b in q['receipts'].items():
        h=Path(p);typ=h.parts[1];m=json.loads(b)
        e=int(re.search(r'(?<!\d)(2\d{8})(?!\d)',p)[1])
        g=x[e];c=int(g['train'])
        assert sample()[e].train==(c,)and c in [5,6]and sample()[e].test==(int(g['test']),)
        if typ=='train':
            src=paths(e,c)[0]
            assert m['mode']=='train'and m['lock']==LOCK and m['sha256']==idx[e,c]['sha256']
            assert not int(idx[e,c]['rows_withheld'])
            assert m['url']=='https://archive.stsci.edu/hlsps/'+product(e,c)
        elif typ in a:
            src=A/typ/f'{e}_{c}.npz'
            assert m['split']==sha((D/a[typ]/'split.json').read_bytes()) and ev[typ][e,c]['sha256']==m['sha256']
            assert m['url']==fc_url(e,c)
        else:
            assert typ=='checks'
            src=A/typ/str(e)/f'mast_{c}.fits'
            assert h.name==src.name+'.json' and m['url']==address(e,c,'mast')
        permitted.extend([str(src),p])
        if typ!='checks':
            assert h==src.with_suffix('.json')and int(m['epic'])==e and m['camp']==c
        out.append(dict(epic=e,primary=g['primary'],center=int(g['center']),campaign=c,source=typ,
              role='spent_discovery',receipt=p,sha256=m['sha256'],meta=sha(b.encode()),utc=m.get('time',m.get('utc'))))
    assert set(permitted)==set(q['names']),set(q['names']).symmetric_difference(permitted)
    assert Counter(u['source']for u in out)==dict(train=81,everest_light=27,everest2=20,checks=2)
    assert set(e['epic']for e in out if e['source']=='train')==set(x)
    v=pd.DataFrame(out)
    return v
def geometry():
    src=check(HASH);assert sha((ROOT/'capacity.json').read_bytes())==ADDENDUM
    h={};index=[]
    for a in src:
        e=a['epic'];c=a['campaign'];p=ROOT/'bounded'/f'{e}_{c}.json'
        if not p.exists():continue
        d=json.loads(p.read_bytes())
        assert d['plan']==HASH and d['url']in a['urls']and d['epic']==e and d['campaign']==c
        assert d['received_compressed']==24576 and 0<d['consumed_compressed']<=24576
        assert d['table_bytes_returned']==0 and d['decoded_bytes']==sum(d['header_bytes']) and len(d['header_bytes'])==2
        assert all(b%2880==0 for b in d['header_bytes'])
        assert [b-a0+1 for a0,b in d['bounds']]==d['shape']and len(d['shape'])==2
        assert d['start']>json.loads((ROOT/'capacity.json').read_bytes())['created']
        h[e]=dict(center=a['center'],**d)
    ids=sorted(h)
    for j,e in enumerate(ids):
        a=h[e]
        for u in ids[:j]:
            b=h[u]
            if a['campaign']!=b['campaign']:continue
            if a['channel']!=b['channel']and a['center']!=b['center']:continue
            same=a['channel']==b['channel']
            def gap(m,n):return max(0,max(m[0],n[0])-min(m[1],n[1])-1)
            dx,dy=[gap(i,k)for i,k in zip(a['bounds'],b['bounds'])]
            pix=(dx*dx+dy*dy)**.5 if same else float('inf')
            index.append(dict(epic=e,peer=u,campaign=a['campaign'],same_group=a['center']==b['center'],same_channel=same,
                center=a['center'],other=b['center'],exterior_pixels=pix,separate=pix>=12.))
    return h,pd.DataFrame(index)
if __name__=='__main__':
    if '--capture'in sys.argv:capture()
    v=check_prior()
    print('History',v.groupby(['source','campaign']).size().to_dict())
    if '--capture'in sys.argv:emit(R/'history.csv',v)
    h,g=geometry()
    print('Stamps',len(h),len(g),'pairs',g.exterior_pixels.min(),'minimum gap')
    if '--finish'in sys.argv:
        assert len(h)==81
        emit(R/'stamp_pairs.csv',g)
