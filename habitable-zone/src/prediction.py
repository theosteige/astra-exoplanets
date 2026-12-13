"""Prospective archive test for vetted ephemerides from the 2-minute search.

Calls never access a new exposure before checking the complete manifest.
Common stellar parameters in the discovery posterior are shared across all
test visits in the likelihood. No fitting or ranking on the test data.
"""
from local_clock import *
from cut_compare import tested,posterior,spec
from hybrid_ffi import parse as parse_ffi
from types import SimpleNamespace
from profile_events import measure
from mixed_review import events
from pathlib import Path
import csv
ROOT=REPORT.parent
def plan(folder,tics):
    r=REPORT/folder;out=r/'blind';out.mkdir(exist_ok=True)
    f=out/'plan.json'
    if f.exists():raise FileExistsError(f)
    files=[r/'triggers.json',r/'catalogue_check.json',r/'diagnostic_replay.json',out/'method.md',REPORT/'discovery/nearby_samples.csv',ROOT/'survey/hybrid/split.json',ROOT/'survey/visits.csv.gz',ROOT/'survey/hybrid/visits.csv.gz']
    files.extend(ROOT/'src'/k for k in 'prediction.py local_clock.py mixed_review.py get_lc.py cut_compare.py hybrid_ffi.py find.py profile_events.py'.split())
    trial=json.loads((r/'triggers.json').read_text())
    assert sha(r/'triggers.json')==(r/'triggers.sha256').read_text().split()[0]
    for n,d in trial['design'].items():assert sha(Path(n))==d
    tr={q['tic']:q for q in trial['trials']}
    two=pd.read_csv(OUT/'visits.csv.gz')
    ff=pd.read_csv(OUT/'hybrid/visits.csv.gz')
    neighbors=pd.read_csv(REPORT/'discovery/nearby_samples.csv')
    batch=[]
    for tic in tics:
        if tic in set(neighbors.tic):raise ValueError('review overlap before planning')
        q=tr[tic]
        for c in [r/str(tic)/'primary.json',r/str(tic)/'draws.csv',ROOT/f'provenance/scix/tic{tic}.json']:files.append(c)
        d=json.loads((r/str(tic)/'primary.json').read_bytes())
        clocks={'dip':dict(sign=1,**{k:v[2]for k,v in d['summary'].items()}),'bright':q['bright']}
        slots=[]
        for sec in q['two_minute_reserved']:
            v=two[(two.tic==tic)&(two.sector==sec)]
            assert len(v)==1 and bool(v.reserved.iloc[0])
            slots.append(dict(kind='spoc2',sector=sec,file=v.file.iloc[0]))
        for sec in q['ffi_reserved']:
            v=ff[(ff.tic==tic)&(ff.sector==sec)]
            assert len(v)==1 and bool(v.reserved.iloc[0])
            t=f'{tic:016d}';seg='/'.join(t[i:i+4]for i in range(0,16,4))
            url=f'https://archive.stsci.edu/hlsps/qlp/s{sec:04d}/{seg}/hlsp_qlp_tess_ffi_s{sec:04d}-{t}_tess_v01_llc.fits'
            slots.append(dict(kind='qlp',sector=sec,url=url,camera=int(v.camera.iloc[0]),ccd=int(v.ccd.iloc[0])))
        assert slots
        assert len(set(v['sector']for v in slots))==len(slots)
        assert not set(v['sector']for v in slots)&set(q['two_minute_discovery']+q['ffi_discovery'])
        batch.append(dict(tic=tic,clocks=clocks,visits=slots))
    p=dict(utc=stamp(),folder=folder,test=batch,phases=384,sha256={str(k.relative_to(ROOT)):sha(k)for k in files})
    f.write_text(json.dumps(p,indent=2)+'\n');f.with_suffix('.sha256').write_text(sha(f)+'  plan.json\n')
    print(p['utc'],sha(f),len(batch),sum(len(h['visits'])for h in batch),flush=True)
def check(folder):
    r=REPORT/folder;dest=r/'blind';f=dest/'plan.json'
    hx=sha(f)
    if f.with_suffix('.sha256').read_text().split()[0]!=hx:raise ValueError('plan')
    a=json.loads(f.read_bytes())
    if a['folder']!=folder:raise ValueError('folder')
    for k,h in a['sha256'].items():
        if sha(ROOT/k)!=h:raise ValueError(k)
    return a,hx,dest
def fetch(folder):
    plan,hx,dest=check(folder)
    root=Path('reserved')/folder;root.mkdir(parents=True,exist_ok=True)
    files=[]
    for tr in plan['test']:
        t=tr['tic']
        for v in tr['visits']:
            sec=v['sector'];kind=v['kind']
            path=root/f'{t}_{sec}.npz';p=path.with_suffix('.json')
            if path.is_file()and p.is_file():
                h=json.loads(p.read_bytes())
                assert h['lock']==hx and h['bundle']==sha(path)
            else:
                utc=stamp();assert utc>plan['utc']
                if kind=='spoc2':
                    a,h=read(t,sec,v['file'],extra=('PDCSAP_FLUX_ERR','SAP_FLUX_ERR'))
                    x=reduce(a)
                    h.update(kind=kind,step=480)
                    store_data=dict(t=x[:,0],p=x[:,1],s=x[:,2],e=x[:,3]*120.)
                else:
                    assert kind=='qlp'
                    resp=session().get(v['url'],timeout=(12,90))
                    if resp.status_code==404:
                        files.append(dict(TICID=t,SECTOR=sec,url=v['url'],lock=hx,utc=utc,missing=404))
                        continue
                    resp.raise_for_status()
                    dat=resp.content
                    x,h=parse_ffi(SimpleNamespace(tic=t),SimpleNamespace(**v),kind,dat)
                    h.update(kind=kind,sha256=digest(dat),url=v['url'],bytes=len(dat))
                    store_data=dict(t=x[:,0],p=x[:,1],s=x[:,2],e=x[:,3])
                assert h['SECTOR']==sec and h['TICID']==t
                b=io.BytesIO();np.savez_compressed(b,**store_data)
                save(path,b.getvalue())
                h.update(utc=utc,lock=hx,bundle=sha(path),received=stamp(),n=len(x))
                save(p,(json.dumps(h,indent=2)+'\n').encode())
            files.append(h)
            print(t,sec,kind,h['n'],h['sha256'][:12],flush=True)
    save(dest/'receipts.json',(json.dumps(files,indent=2)+'\n').encode())
def retrieve(folder,items,code,trial):
    t=trial['tic'];q={m['SECTOR']:m for m in items if m['TICID']==t};rows=[]
    assert set(q)==set(v['sector']for v in trial['visits'])
    for v in trial['visits']:
        sec=v['sector'];h=q[sec]
        if h['lock']!=code:raise ValueError('receipt lock')
        if h.get('missing')==404:continue
        path=Path('reserved')/folder/f'{t}_{sec}.npz'
        assert sha(path)==h['bundle'] and h['kind']==v['kind']
        with np.load(path)as f:
            rows.append((h,f['t'],f['p'],f['s'],f['e']))
    return rows
def score(folder):
    plan,hx,dest=check(folder)
    rec=json.loads((dest/'receipts.json').read_bytes())
    rows=[];phase=[];summary=[];marg=[]
    for tr in plan['test']:
        tic=tr['tic'];data=retrieve(folder,rec,hx,tr)
        draws=pd.read_csv(dest.parent/str(tic)/'draws.csv').to_numpy()
        pieces=spec(data)
        for j,beam in [(2,'primary'),(3,'alternate')]:
            m=posterior(data,draws,j)
            marg.append(dict(tic=tic,beam=beam,**m))
            print(tic,'posterior',beam,len(m['events']),m['log_ratio'],flush=True)
        for tag,pred in tr['clocks'].items():
            if not pred:continue
            result,ev=tested(pieces,pred)
            for x in ev:rows.append(dict(tic=tic,clock=tag,**x))
            if not result:
                summary.append(dict(tic=tic,clock=tag,n=0,passed=False))
                print(tic,tag,'no coverage',flush=True);continue
            a=result[0];c=pred['btjd'];p=pred['period'];tau=pred['hours']/24.;sg=pred['sign']
            pack=[]
            for i in range(1,plan['phases']+1):
                off=i/(plan['phases']+1.)
                if min(off,1.-off)*p<2*tau:continue
                e=events(pieces,p,c+off*p,tau,second=False,quad=False)
                z=measure(e,'p',sg)
                if not z:continue
                use=.44<=(a['err']/z['err'])**2<=2.3
                if use:pack.append(z['z'])
                phase.append(dict(tic=tic,clock=tag,phase=off,include=use,n=z['n'],z=z['z'],err=z['err']))
            width=max(1.,mad(np.array(pack)))if len(pack)>3 else 10.
            adj=a['z']/width;rank=(1+sum(v>=a['z']for v in pack))/(1+len(pack))
            good=bool(len(pack)>=90 and rank<=.01 and adj>=4.5 and a['log_ratio']>=6.)
            if tag=='dip':good=bool(good and marg[-2]['log_ratio']is not None and marg[-2]['log_ratio']>=3.)
            out=dict(tic=tic,clock=tag,**a,alternate=result[1]['z']if len(result)>1 else None,offphase_scale=width,z_corr=adj,n_shifts=len(pack),rank=rank,passed=good)
            summary.append(out)
            print(tic,tag,a['n'],round(a['depth_ppm']),round(a['err']),round(adj,3),round(rank,4),good,flush=True)
    for f,v in [('events',rows),('scores',summary),('phase',phase)]:pd.DataFrame(v).to_csv(dest/(f+'.csv'),index=False)
    (dest/'posterior.json').write_text(json.dumps(marg,indent=2)+'\n')
if __name__=='__main__':
    mode=sys.argv[1];folder=sys.argv[2]
    if mode=='plan':plan(folder,list(map(int,sys.argv[3:])))
    elif mode=='check':check(folder)
    elif mode=='fetch':fetch(folder)
    elif mode=='score':score(folder)
    else:raise ValueError(mode)
