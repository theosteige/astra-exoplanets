"""Audit all spent discovery products in a sky group, including excluded directions."""
from pathlib import Path
import csv,sys,json,re,gzip
from collections import Counter
from compacts_headers import rows,sha,blob,keep,sample
from acquire import LOCK,product,paths,D,A
from block19_catalog import emit
from everest_prefix import url as fc_url
from check_products import address
import pandas as pd
CG="8393ddcfcc7511c2b034ea0affa3e9942c26f3cc0f55e495a633270681ee2e72"
NOMINAL="e8c21dc56f4abca815ca2846d6a808dd1b5153c8807335b0f437eb56b04bd0ec"
R=D/'interlock'
ROOT=R/'footprints'
GUARD=ROOT/'members.csv'
PLAN=ROOT/'plan.json'
F=Path('findings/interlock')
B=Path('tmp/interlock')
SAVED=R/'history.json.gz'
def group():
    assert sha(GUARD.read_bytes())==CG
    m={int(v['epic']):v for v in rows(GUARD)if v['group_admit']=='True'}
    assert len(m)==86 and sum(v['primary']=='True'for v in m.values())==56
    assert all(v['TESS']==v['other_external']=='forbidden' for v in m.values())
    return m
def capture():
    keep(GUARD,(B/'accepted.csv').read_bytes())
    keep(ROOT/'nominees.csv',(B/'prospective.csv').read_bytes())
    assert sha((ROOT/'nominees.csv').read_bytes())==NOMINAL
    x=group()
    # Only file labels and exact previous receipts. No photometric bytes.
    data={};extra=[]
    for p in sorted(A.rglob('*')):
        q=re.search(r'(?<!\d)(2\d{8})(?!\d)',str(p))
        if not q or int(q[1])not in x:continue
        if p.parts[1]=='interlock':continue
        if p.is_file():
            extra.append(str(p))
            if p.suffix=='.json'and p.name!='summary.json':data[str(p)]=p.read_text()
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
        elif typ=='records':
            assert e==211792422 and p.endswith(('.raw.json','.csv.json'))
            permitted.extend([p,p[:-5]])
            assert set(m)=={'url','sha256','size','time'}and len(m['sha256'])==64
            continue
        else:
            assert typ=='checks'
            src=A/typ/str(e)/f'mast_{c}.fits'
            assert h.name==src.name+'.json' and m['url']==address(e,c,'mast')
        permitted.extend([str(src),p])
        if typ!='checks':
            assert h==src.with_suffix('.json')and int(m['epic'])==e and m['camp']==c
        out.append(dict(epic=e,primary=g['primary'],center=int(g['center']),campaign=c,source=typ,
              role='spent_discovery',receipt=p,sha256=m['sha256'],meta=sha(b.encode()),utc=m.get('time',m.get('utc'))))
    permitted.append('archive/records/211792422/summary.json')
    assert Counter(p.startswith('archive/records')for p in q['names'])[True]==13
    assert set(permitted)==set(q['names']),set(q['names']).symmetric_difference(permitted)
    assert Counter(u['source']for u in out)==dict(train=86,everest_light=34,everest2=29,checks=5)
    assert set(e['epic']for e in out if e['source']=='train')==set(x)
    assert {p['epic']for p in out if p['source']=='checks'}=={211615432,211792422,211796220,212467016,212748291}
    v=pd.DataFrame(out)
    assert not v.duplicated(['epic','source','campaign']).any()
    assert len(set(v[v.source.isin(a)].epic))==63
    assert {e for e,r in x.items() if r['primary']=='True'}<=set(v[v.source.isin(a)].epic)
    return v
if __name__=='__main__':
    if '--capture' in sys.argv:capture()
    v=check_prior()
    if '--capture'in sys.argv:emit(R/'history.csv',v)
    print('History',v.groupby(['source','campaign']).size().to_dict())
    print('Total',len(v),'at',v.epic.nunique(),'primary',sum(v.primary.eq('True')))
