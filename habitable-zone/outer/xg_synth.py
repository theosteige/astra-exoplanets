"""Synthetic event and gravity/alias checks before any new time series."""
from ih_check import synthetic
from xg_stress import *
def calibration():
    z=synthetic()
    rng=np.random.default_rng(219254)
    visits=[];p,c,h=64.27,6.24,.17;s=1;r=.415
    d=(1.6/r/RATIO)**2
    for j in range(6):
        t=np.arange(c+p*j-3.,c+p*j+3.,1./720.)
        u=ev.integrated((t-c-p*j)/h,1./720./h)
        x=rng.normal(size=len(t));a=rng.normal(size=len(t));b=rng.normal(size=len(t))
        y=.00065*rng.normal(size=t.size)-d*u+.00009*x
        A={k:np.ones_like(t)for k in TERMS}
        A.update(TIME=t,QUALITY=np.zeros(t.size),PDCSAP_FLUX=1.+y,SAP_FLUX=1.+y+.0002*rng.normal(size=t.size),MOM_CENTR1=x,MOM_CENTR2=a,SAP_BKG=b)
        visits.append(setup(dict(sector=j),A))
    lines=[]
    for sign in [1,-1]:
        vs=[dict(v,pdc=v['pdc']*sign,sap=v['sap']*sign)for v in visits]
        k,seen=refit(vs,p,c,h,sign,r)
        q=dict(hours=24*h,sign=sign,period=p,**{'local_'+key:v for key,v in k.items()});challenge(vs,q,seen)
        if not q['nuisance_pass']:raise ValueError('challenge')
        annotate(q,seen,[ [('outer',2*p,.01)],60.,[(58.,100.)],[(62.,99.)] ],330.)
        if not q['clearance']or not q['stress_clearance']or q['prior']or not q['other_harmonics']:raise ValueError('harmonic')
        annotate(q,seen[::2],[ [('outer',2*p,.01)],60.,[(58.,100.)],[(62.,99.)] ],330.)
        if not q['prior']:raise ValueError('alias')
        lines.append(q['nuisance_z'])
    if lines[0]!=lines[1]:raise ValueError('symmetry')
    z['nuisance_mirror']=lines
    return z
if __name__=='__main__':print(calibration()['nuisance_mirror'])
