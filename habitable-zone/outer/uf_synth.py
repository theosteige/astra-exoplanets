"""Synthetic cadence controls to verify search, inversion and aliases without real observations."""
from uf_search import *
def fake():
    rng=np.random.default_rng(27496935)
    p=7.174319;ref=2000.873;h=.91/24.;rad=.143;rp=1.6
    vs=[]
    for sec,start in [(21,2000.),(47,2716.)]:
        dt=(30. if sec<27 else 10.)/1440.
        t=np.arange(start,start+25.3,dt);t=t[(t-start<12.)|(t-start>13.4)]
        shape=integrated(((t-ref+.5*p)%p-.5*p)/h,dt/h)
        y=rng.normal(0.,.0019*np.sqrt(1./24./dt),size=len(t))-(rp/RATIO/rad)**2*shape
        A=dict(time=t,cal_aper_flux=1.+y,cal_psf_flux=1.+y+rng.normal(0.,.0016,size=len(t)),TESS_flags=np.zeros(len(t)),TGLC_flags=np.zeros(len(t)))
        vs.append(prep(dict(sector=sec),A))
    a,z=study(vs,4.7,23.5,rad)
    u=sum(t['bound']for t in z)
    detected=[r for r in a if r['sign']==1 and abs(r['period']-p)<.002]
    if not detected:raise ValueError('missed synthetic')
    x=detected[0]
    rev=[dict(t,y=-t['y'])for t in vs]
    b,y=study(rev,4.7,23.5,rad)
    def key(f,sign):return [(t['sign']*sign,t['period'],t['t0'],t['z'],t['z_psf'],t['drop'])for t in f]
    if sorted(key(a,1))!=sorted(key(b,-1)):raise ValueError('nonidentical rank or data')
    family(a,u*10)
    if not x['qualified']:raise ValueError('cut '+repr(x))
    return dict(radius=rp,injected=p,found=x['period'],score=x['z'],rank=a.index(x)+1,number_retained=len(a),examined=sum(t['examined']for t in z),bound=u,mirror=True)
if __name__=='__main__':print(fake())
