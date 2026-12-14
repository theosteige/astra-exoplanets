"""Check sign inversion, nulls and exposure gaps on generated 120-second data only."""
from me_experiment import *
def synthetic(sign=1,mode='yes'):
    seed=np.random.Generator(np.random.PCG64(198401))
    ref=2458450.0
    r=dict(which='sim',tic='101',obj='generated',role='prospective',sign=sign,epoch_bjd=ref+1.1,period=8.41,hour=1.56,v00=0.,v01=0.,v11=0.,jitter_min=5.,r_proxy=1.3,depth_ppm=5100.)
    a={'sim':accum(1+NROT)};events=[]
    for k in range(5):
        t=ref+k*200.+np.arange(18901)/DAY
        m=dict(tic=101,sector=10+k,start_bjd=t.min(),end_bjd=t.max())
        p=r['period'];h=r['hour'];u=abs((t-r['epoch_bjd']+.5*p)%p-.5*p)*24.
        d=5100. if mode=='yes'else 0.
        f=seed.normal(0.,3000.,len(t))-d*np.clip(.5+(.5*h-u)/(.18*h),0.,1.)
        ok=(u>2.*h)if mode=='gap'else np.ones(len(t),bool)
        b=setup(t[ok],1.+sign*f[ok]*1.e-6,1.+.93*sign*f[ok]*1.e-6)
        events.extend(segment(b,m,[r],a))
    vals=outcome(a['sim'])
    out=report(r,events,vals[0],rank(vals[0],vals[1:]),vals[1:],166)
    print(sign,mode,out['status'],out['n'],round(out['z'],3),round(out['depth'],1),out['bonf_p'],out['family_p'])
    return out
def selftest():
    d=synthetic();f=synthetic(-1)
    assert d['status']=='repeat'and f['status']=='mirror repeat'and abs(d['z']-f['z'])<.1
    assert synthetic(1,'no')['status']=='failed'
    assert synthetic(-1,'gap')['status']=='insufficient'
if __name__=='__main__':selftest()
