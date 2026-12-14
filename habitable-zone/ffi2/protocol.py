"""Frozen shared held-out measurement functions, applicable to prior controls or planned trials."""
from clocks import *
def aperture(data,scale):
    # Fix the denominator **before** pixel access. A static blend can cause
    # negative apparent baselines under a sky projection without reversing dips.
    t=data['time'];f=data['flux'];q=data['quality'];dt=float(data['dt'])
    x=float(data['x']);y=float(data['y']);ok=(q==0)&np.isfinite(t)&np.isfinite(f).all(axis=(1,2))
    stats=dict(nraw=len(t),n=int(ok.sum()),scale=scale,x=x,y=y,dt=dt)
    if ok.sum()<9 or np.any(np.diff(t[ok])<=0):stats.update(reason='invalid_times');return None,stats
    t=t[ok];w=weights(x,y,'gaussian',.78)
    series=np.einsum('ijk,jk->i',f[ok].astype(float),w)
    mu=float(np.median(series));v=(mu-series)/scale;sig=white(v)
    if not np.isfinite(sig)or sig<=0:stats.update(reason='invalid_sigma');return None,stats
    stats.update(median_coefficient=mu,white=sig,start=t[0],end=t[-1],reason=None)
    return (t,v,dt,sig),stats
def coefficient_scale(tmag):
    # Approximate nominal TESS count rate times the response of an ideal
    # unnormalized Gaussian basis. Constant across sectors and times. It cancels
    # out of the detection scores and is unsuitable as a true planetary depth.
    return 10.**(.4*(20.44-tmag))/(2*np.pi*.78**2)
def test_series(raw,model,opposite):
    if not raw:return dict(covered=False,reason='No usable visit',passed=False)
    point_score=point(raw,model);integral=marginalized(raw,model)
    control=point(raw,opposite)
    inverted=point(raw,dict(model,sign=-1))
    same_model=(point_score['passed']and integral['passed']and not control['passed'])
    return dict(covered=True,point=point_score,integrated=integral,opposite=control,inverted=inverted,passed=bool(same_model))
def recover_control():
    g=5262666416118954368;ref=read(F/f'predictions/{g}.json')
    model=read_training('clock_control.json.gz')['clock']
    star=pd.read_csv(F/'cohort.csv',nrows=6);r=star[star.source_id==g].iloc[0]
    scale=coefficient_scale(r.tmag)
    rows=[]
    for s in [97,98]:
        p=F/f'heldout/{g}_s{s:03d}.npz'
        assert sha(p)==read(p.with_suffix('.json'))['extracted_sha256']
        with np.load(p)as f:
            v={k:z for k,z in f.items()};v['time']=v.pop('t')
            result,meta=aperture(v,scale)
            print('REFERENCE',s,'constant norm',scale,'median measured',meta['median_coefficient'],flush=True)
            rows.append((s,*result))
    pt=point(rows,model);mg=marginalized(rows,model)
    assert pt['passed']and mg['passed']
    for key,q in [('fixed',pt),('integrated',mg)]:
        print('CONTROL',ref['control'],key,q['adjusted'],q['phase_p'],q['adjdrop'],q['adjsec'],q['passed'],flush=True)
    dump(dict(reference='TOI-715 b. Reused control.',fixed=pt,integrated=mg),Path('protocol_control.json.gz'))
def read_training(p):return json.loads(gzip.decompress(Path(p).read_bytes()))
def train(names):
    work=jobs()
    for name in names:
        idx,j=map(int,name.split('.'));g=list(work)[idx-1];r,ls=work[g]
        h=read_training(f'timing/{g}_{j}.json.gz');model=h['test_clock'];opp=h['opposite']
        alt=dict(sign=-1,epoch=opp['epoch'],period=opp['period'],dur=opp['duration'])
        rows=[]
        for s,c,d,k in ls:
            p=C/f'{g}_{s}.npz'
            if not p.exists():continue
            rec=read(p.with_suffix('.json'))
            assert rec['s']==s and rec['role']==k and rec['split']==SPLIT and rec['sha256']==sha(p)
            with np.load(p)as fp:
                res,info=aperture(fp,coefficient_scale(r.tmag))
                if res:rows.append((s,*res))
        if not rows:continue
        x=test_series(rows,model,alt)
        for key in ['point','integrated','opposite']:
            q=x[key]
            print('SAME',name,key,'score',q.get('adjusted'),'drop',q.get('adjdrop'),'dsec',q.get('adjsec'),'sector',q.get('sector',q.get('sectors')),flush=True)
        dump(x,Path('timing')/f'{g}_{j}.extraction.json.gz')
if __name__=='__main__':
    if sys.argv[1]=='control':recover_control()
    else:train(sys.argv[1:])
