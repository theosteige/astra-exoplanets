"""Read-only audit of the separated Kepler and old-TIC/new-FFI searches.
Only the archived assignments, receipts and summaries are necessary.
Use --record after the final test to store counts and matched byte hashes.
"""
from pathlib import Path
import sys,json,hashlib,gzip,zipfile,collections
import pandas as pd
BASE=Path(__file__).resolve().parents[1]
K=BASE/'temper'
R=BASE/'revisit'
def h(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads(path.read_bytes())
def verify(p,root):
    assert h(p)==p.with_suffix('.sha256').read_text().split()[0]
    x=read(p)
    for f,z in x['files'].items():
        assert (root/f).resolve().is_relative_to(root) and h(root/f)==z,(p.name,f)
    return x
def counts(scores,sign,z='p_z'):
    d=scores[scores.sign==sign]
    return dict(total=len(d),passes=int(d.passes.fillna(False).sum()),covered=int((d.p_n>0).sum()),
                maximum=float(d[z].max()),numbers_at_3=int((d[z]>=3).sum()),two_or_more=int((d.p_n>=2).sum()))
def audit_k():
    roster=pd.read_csv(K/'roster.csv.gz').set_index('KIC')
    lock=h(K/'allocation.json'); assert lock==(K/'allocation.sha256').read_text().split()[0]
    t0=read(K/'allocation.json')['utc']
    seen=set();stars=set();tot=collections.Counter();byhash=set()
    for f in sorted(K.glob('discovery/rows_*.json')):
        meta=read(f);b=f.with_suffix('.zip')
        assert h(b)==meta['sha256'] and lock==meta['allocation_sha256']
        with zipfile.ZipFile(b) as z:
            assert z.testzip() is None
            check=0
            for name in z.namelist():
                if not name.endswith('.json.gz'):continue
                rec=json.loads(gzip.decompress(z.read(name)))
                k=rec['KIC'];a=roster.loc[k];check+=1
                assert k not in stars and set(rec['train'])==set(map(int,a.train.split()))
                stars.add(k)
                assert not set(rec['train']).intersection(map(int,a.test.split()))
                assert rec['lock']==lock and set(rec['train'])==set(rec['missing']+[r['QUARTER']for r in rec['records']])
                for r in rec['records']:
                    key=(k,r['QUARTER'])
                    assert r['KEPLERID']==k and key not in seen and r['utc']>t0
                    assert r['sha256'] not in byhash
                    byhash.add(r['sha256']);seen.add(key)
            assert check==meta['count']
        for key in ['count','retrieved','absent','bytes_read','scans','reviews','stars_reviewed']:tot[key]+=meta[key]
    assert stars==set(roster.index) and tot['retrieved']==len(seen)
    targets=set();tt=set();used=set();missing=set();batches={};tab=[];controls=[]
    for f in sorted(K.glob('*/prospective.json')):
        p=verify(f,BASE);b=f.parent/'blind'
        assert p['targets']==read(f.parent/'forecasts.json')
        hosts=set();c=set()
        for z in p['targets']:
            k=z['KIC'];assert k not in targets
            assert set(z['test'])==set(map(int,roster.loc[k].test.split()))
            assert set(z['train'])==set(map(int,roster.loc[k].train.split()))
            targets.add(k);hosts.add(k)
            if z['benchmark']:c.add(k)
            tt.update((k,j)for j in z['test'])
        rec=read(b/'receipts.json')
        for r in rec:
            key=(r['KEPLERID'],r['QUARTER'])
            assert key in tt and key not in seen and key not in used and key[0] in hosts
            assert key not in missing
            if r.get('missing'):
                assert 'sha256' not in r
                missing.add(key);continue
            assert r['utc']>p['utc'] and r['sha256'] not in byhash
            used.add(key);byhash.add(r['sha256'])
        x=pd.read_csv(b/'scores.csv')
        assert set(x.KIC)==hosts
        assert all(set(group.sign)=={-1,1} for k,group in x.groupby('KIC') if k not in c)
        controls.append(x[x.KIC.isin(c)]);tab.append(x[~x.KIC.isin(c)])
        batches[f.parent.name]=dict(sha256=h(f),clock=p['utc'],observations=sum('sha256' in r for r in rec),receipt_sha=h(b/'receipts.json'),scores=h(b/'scores.csv'))
    assert used|missing==tt and not used&missing
    science=pd.concat(tab);ctrl=pd.concat(controls)
    return dict(allocation=lock,discovery=dict(tot),overlap=len(seen & tt),assigned=len(tt),received=len(used),missing=sorted(missing),unique_holds=len(targets),
        batches=batches,science_dip=counts(science,1),science_bright=counts(science,-1),controls_dip=counts(ctrl[ctrl.tag=='dip'],1),controls_bright=counts(ctrl[ctrl.tag=='bright'],-1),catalogue=counts(ctrl[~ctrl.tag.isin(['dip','bright'])],1))
def audit_r():
    keys=lambda d:set(zip(d.tic,d.sector))
    d=keys(pd.read_csv(R/'discovery.csv.gz'));t=keys(pd.read_csv(R/'reserve.csv.gz'))
    assert not d&t
    x={};seen=set()
    for f in sorted(R.glob('release/*/plan.json')):
        p=verify(f,BASE)
        b=f.parent;v=read(b/'visits.json');s=pd.read_csv(b/'score.csv')
        assert h(f)==v['lock'] and v['start']>p['utc']
        assert [r['job'] for r in v['visits']]==p['jobs']
        for r in v['visits']:
            assert r['start']>p['utc'] and r['lock']==h(f)
            j=r['job'];key=(j['tic'],j['sector'])
            assert key not in seen
            if b.name!='known':assert key in t and key not in d
            seen.add(key)
        photos=read(b/'photometry.json')
        keep=[r for r in photos if 'hash' in r]
        assert set(h(a)for a in (b/'flux').glob('*.npz'))==set(r['hash'] for r in keep)
        assert all(len(a)==2 and set(a.sign)=={-1,1}for _,a in s.groupby('tic'))
        assert set(s.tic)==set(j['tic']for j in p['jobs'])
        x[b.name]=dict(forecast=h(f),clock=p['utc'],started=v['start'],visits=len(p['jobs']),extracted=len(keep),
            signed=counts(s,1,'cal_z'),inverted=counts(s,-1,'cal_z'),tables={v:h(b/v) for v in ('events.csv','score.csv','photometry.json','visits.json','offsets.csv.gz','predictive.json')})
    return dict(discovery=len(d),reserve=len(t),overlap=len(d&t),releases=x)
if __name__=='__main__':
    for folder,func in [(R,audit_r),(K,audit_k)]:
        res=func();data=json.dumps(res,sort_keys=True,indent=2)+'\n'
        f=folder/'receipt_audit.json'
        if f.exists():assert f.read_text()==data
        elif '--record' in sys.argv:f.write_text(data)
        print(folder.name,{k:v for k,v in res.items()if k not in ('batches','releases')},flush=True)

