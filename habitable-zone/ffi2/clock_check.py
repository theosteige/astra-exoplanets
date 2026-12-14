"""Self-check for timing and weighted phase tests. Uses prior positive control or synthetic data."""
from clocks import *
def synthetic():
    rng=np.random.default_rng(528311)
    raw=[];p=8.19;ep=2019.31;d=1.21;depth=.004
    for sec,base,dt in [(1,2000.,.0208333333),(2,2268.,.0069444444),(3,2800.,.0023148148)]:
        t=np.arange(base,base+25.,dt);t=t[rng.random(len(t))>.12]
        x=((t-ep+.5*p)%p-.5*p)*24.
        from scene import trapezoid
        sig=.005*sqrt(.00231481481/dt)
        y=trapezoid(x,d,dt*24,.10)*depth+rng.normal(0.,sig,len(t))
        raw.append((sec,t,y,dt,sig))
    grid=ep+np.linspace(-3.,3.,140)
    a=testphases(packed(raw),grid,p,d,.1,1)
    b=np.array([rows(window(raw,t,p,d,1),[0.,0.,d,.1])[:,5:].sum(axis=0)for t in grid])
    err=np.max(abs(a[:,:2]-b)/np.maximum(abs(b),1.))
    assert np.allclose(a[:,:2],b,rtol=1.e-8,atol=1.e-6),err
    corr=distribution(raw,ep,p,d,.19);neg=[(s,t,-y,dt,sig)for s,t,y,dt,sig in raw]
    mir=distribution(neg,ep,p,d,.19,sgn=-1)
    assert np.array_equal(corr[1],mir[1])
    q=point(raw,corr[0]);n=point(neg,mir[0])
    for k in ['z','n','depth','phase_mad','phase_p','adjdrop','passed']:assert q[k]==n[k],k
    print('SYNTHETIC',err,'joint timing modes',len(corr[0]['draws']),'recovered depth',q['depth'],'z',q['adjusted'],'sign replay equality',True,flush=True)
def prior():
    g=5262666416118954368
    rec=read(F/f'predictions/{g}.json')
    assert rec['control']=='TOI-715 b'
    raw=[]
    for sec in [97,98]:
        fn=F/f'heldout/{g}_s{sec:03d}.npz'
        assert sha(fn)==read(fn.with_suffix('.json'))['extracted_sha256']
        with np.load(fn)as h:
            data={k:v for k,v in h.items()};data['time']=data.pop('t')
            v,m=extract(data);raw.append((sec,*v))
    r,star,cs=next(q for q in named_controls('D')if q[0].source_id==g)
    d=rec['duration_hours'];p=rec['period_days'];ep=rec['t0_btjd']
    clock,_=distribution(data_for(cs),ep,p,d,r.rad)
    pt=point(raw,clock);mg=marginalized(raw,clock)
    for label,q in [('point',pt),('integrated',mg)]:
        print('REUSED CONTROL',rec['control'],label,'z',q['adjusted'],'adjdrop',q['adjdrop'],'adjsec',q['adjsec'],'p',q['phase_p'],'passed',q['passed'],flush=True)
    assert pt['passed']
    dump(dict(label='Retrospective control only',clock=clock,point=pt,marginalized=mg),Path('clock_control.json.gz'))
if __name__=='__main__':
    synthetic();prior()
