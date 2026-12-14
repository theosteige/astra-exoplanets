"""A supplemental two-fold detector projection on the original discovery visits.
This mode neither opens nor changes any hold-out. Exclude all forecast directions.
"""
from cross_basis import *
from diagnose import data_for,summary,packed,corroborate,dump
from scipy.ndimage import maximum_filter1d
from evaluate import frame,report
OUT=Path('cross_checks')
@lru_cache(maxsize=1)
def descriptor():
    info=read(CROSS/'manifest.json')
    assert info['split']==SPLIT and info['program']==sha('cross_basis.py')
    return info['banks']
@lru_cache(maxsize=170)
def bank(k):
    notes=descriptor()
    if k not in notes:return
    f=CROSS/(k+'.npz')
    assert sha(f)==notes[k]['sha256']
    with np.load(f)as h:return {x:h[x]for x in h.files}
def change(curve,r):
    key=f'{curve.sec}_{curve.cam}_{side(r.source_id)}'
    model=bank(key)
    if not model:return curve,None
    assert int(r.source_id)not in model['ids']
    at=times(curve.time,r,model['R'],float(model['te']))
    bins=(at-float(model['offset']))/float(model['dt']);ix=np.rint(bins).astype(int)
    valid=(ix>=0)&(ix<len(model['good']))
    ix=np.clip(ix,0,len(model['good'])-1)
    valid&=model['good'][ix]&(abs(bins-ix)<.28)
    if valid.mean()<.7:return curve,None
    X=model['X'][ix].astype(float)
    other=model['partial'][ix,curve.ccd-1].astype(float)
    if np.std(other[valid])>.01:X=np.column_stack([X,other/np.std(other[valid])])
    # Reject strong coherent excursions at the detector time, never by target sign.
    X[~valid]=0.
    contam=valid & ((np.abs(X[:,0])>4.6)|(np.max(np.abs(X),axis=1)>6.5))
    block=maximum_filter1d(contam.astype('i1'),max(1,2*int(.0038/curve.dt)+1))>0
    out=curve.y.copy();weight=valid&~block
    if weight.sum()<max(200,.68*len(weight)):return curve,None
    design=np.column_stack([np.ones(len(out)),X]);pred,gain=project(out[weight],design[weight],curve.sig)
    if gain>max(22.,4.0*design.shape[1]):out[weight]-=pred
    ok=~block;left=out[ok];sigma=max(.78*curve.sig,white(left))
    info=dict(bank=key,retained=int(ok.sum()),total=len(ok),gain=float(gain),sigma_ratio=float(sigma/curve.sig))
    return replace(curve,y=np.clip(left,-5.5*sigma,5.5*sigma),time=curve.time[ok],sig=sigma),info
def matched(r,basecurves):
    pairs=[change(c,r) for c in basecurves]
    return [d[0]for d in pairs],[d[1]for d in pairs if d[1]]
def screen(r,g,work):
    _,meta,cs=load(g,work)
    if len(cs)<2:return
    xx,adjustments=matched(r,cs)
    if not adjustments:return
    peaks=scored(r,xx,cap_extra=30)
    m=stats(xx)
    m.update(tic=meta['ids'][0],skip='',survey_id=r.survey_id,source_id=g)
    tests=[];other={'standard':data_for(cs)};pack=packed(data_for(xx))
    for s in [1,-1]:
        pks=[a for a in peaks if a['sign']==s and a['rank']>=(5.1 if a['rp']<=1.75 else 5.35)and a['rp']<=2.92 and a['drop']>=3.2][:4]
        for pk in pks:
            v=summary(r,xx,pk,arrays=pack)
            if not v:continue
            v['opposite']=max([q['rank']for q in peaks if q['sign']==-s]or[0.])
            v['standard']=corroborate(v,other['standard'])
            if v['adjusted']>=5.72 and v['rp']<=2.8 and v['n']>=2:
                for key,method,clean in [('unfiltered','combo',False),('ap','ap',True),('psf','psf',True)]:
                    if key not in other:other[key]=data_for(load(g,work,method,clean)[2])
                    v[key]=corroborate(v,other[key])
            tests.append(v)
    return dict(metrics=m,tests=tests,projection=adjustments,peaks=peaks)
def controls():
    for mode in ['D','mix']:
        for r,star,cs in named_controls(mode):
            reduced,source=matched(r,cs)
            peaks=scored(r,reduced,'control',cap_extra=30)
            hits=[i+1 for i,p in enumerate(peaks)if p['sign']==1 and abs(p['period']/star['period']-1)<.0015]
            mirror=scored(r,[q.sign(-1)for q in reduced],'control',cap_extra=30)
            for s in [1,-1]:
                a=[p for p in peaks if p['sign']==s];b=[dict(p,sign=s) for p in mirror if p['sign']==-s]
                assert a==b
            print('CONTROL',mode,star['name'],'folds',len(source),len(cs),star['period'],summarize(peaks,1),'matched',hits[:2],'signed exact',flush=True)
def run(lo,hi):
    work=jobs();OUT.mkdir(exist_ok=True);start=time.monotonic();n=0;cnt=0
    print('MODE',utc(),lo,hi,'driver',sha(__file__),'bank',sha(CROSS/'manifest.json'))
    for g,(r,ls) in list(work.items())[lo-1:hi]:
        p=OUT/f'{g}.json.gz'
        if p.exists()or not paths(g)[1].exists():continue
        if Path(f'forecasts/{g}.json').exists()or Path(f'reserve/{g}_attempt.json').exists():continue
        # Give larger search grids to relatively low-noise and well-covered sources.
        if max(r.discovery_z24,r.test_z24)<4.85 and r.dn<5 and r.lane!='pair':continue
        q=screen(r,g,work)
        if not q:continue
        dump(q,p);n+=1;cnt+=len(q['tests'])
        if n%100==0:print(r.survey_id,n,cnt,round(time.monotonic()-start,2),flush=True)
    print('DONE',lo,hi,n,cnt,round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='controls':controls()
    elif sys.argv[1]=='report':report(*frame(OUT),key='cross_summary')
    else:run(*map(int,sys.argv[1:]))
