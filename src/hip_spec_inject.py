"""ESPRESSO moving-companion injection test in rectified data.
The offsets, phases and amplitudes used here are recorded in reports/hip8152_tests.md.
Uses cubic interpolation on injection and linear on matched recovery. A matched
template is intentionally optimistic. The secondary runs include broadening and
template mismatch. These are tests in the spectrograph aperture only.
"""
from hip_blend_checks import *
from hip_orbit_controls import search
from itertools import product as combos
import json,os
from dataclasses import asdict,dataclass
IDIR=BD/'injections'
IDIR.mkdir(exist_ok=True)
@dataclass
class Inj:
    star:str
    match:str
    sys:float
    k:float
    fac:int
    ppm:int=800
    vsini:float=0.
    mode:str='grid'
    def name(self):
        return ('_'.join(map(str,asdict(self).values()))).replace('.','p')
def rotate(f,vsini,ld=.6):
    if not vsini:return f
    # Linear limb darkening profile integrated over the stellar disc.
    m=int(vsini/VPIX)
    u=np.maximum(0.,1.-(np.arange(-m,m+1)*VPIX/vsini)**2)
    q=2.*(1.-ld)*np.sqrt(u)+np.pi*ld*u/2.
    return np.convolve(f,q/q.sum(),mode='same')
@lru_cache(32)
def full(star,vsini):
    return rotate(reference(star,impl.arrays()[0][23001:23011])[0],vsini)
def injections():
    for a,b,d,f in combos(['HD20794','GJ9827','GJ887','GJ699'],enumerate([-27.23,.30,38.24]),enumerate([5.77,23.4,63.1]),[1,2]):
        i,g=b;j,v=d
        yield Inj(a,a,g,v*(-1.)**(i+j+f),f)
    for a,z,v in combos(['HD20794','GJ887','GJ699'],[4.,10.,25.,50.],[23.4,63.1]):
        yield Inj(a,a,-27.23 if v==23.4 else .30,v,1 if v==23.4 else 2,800,z,'broad')
    for a,b in [('HD40307','GJ887'),('GJ9827','GJ887'),('GJ887','HD20794'),('GJ699','GJ887'),('GJ887','GJ699')]:
        for vs in (0.,10.,25.):
            yield Inj(a,b,.30,23.4,1,800,vs,'mismatch')
    for a,k,ppm in combos(['GJ887','HD20794','GJ699'],[-26.,26.],[160,400,800,2500]):
        yield Inj(a,a,-40.,k,2,ppm,0.,'counter')
def anchor(star,tr):
    x=np.load(BD/f'ccf_{star}.npz')
    c,G,w=[x[k] for k in ['c','G','w']]
    return estimate(c,G,w,tr)
def estimate(c,G,w,tr):
    scale=design_power(G,tr,w)[0]**.5
    z=contributions(c,tr,w).sum()/scale
    return z,z*1e6/scale,1e6/scale
def measure(a):
    fn=IDIR/(a.name()+'.json')
    if fn.exists():return json.loads(fn.read_text())
    start=time.monotonic()
    vel=track(a.sys,a.k,a.fac)
    before,ppm0,_=anchor(a.match,vel[None,:])
    obj=preproc(inject=(full(a.star,a.vsini),vel,a.ppm*1e-6))
    c,G,info=correlate_templates(obj,a.match)
    w=obj.timeweight
    z,ppm,s=estimate(c,G,w,vel[None,:])
    grid=np.sin(np.array([2.,1.])[:,None]*np.pi*(TIME[None,:]-E)/P)/(2.*VPIX)
    sol=search(c,G,w,grid)
    jj=sol[:,0].argmax();zmax,kmax,gmax=sol[jj,:3];gmax*=2*VPIX
    match=jj+1==a.fac and abs(kmax-a.k)<4.1 and abs(gmax-a.sys)<3.1
    q=dict(**asdict(a),before=before,flux_before=ppm0,after=z,flux_after=ppm,error=s,retrieval=(ppm-ppm0)/a.ppm,zmax=zmax,kmax=kmax,gmax=gmax,fmax=int(jj+1),found=bool(match),wall=time.monotonic()-start)
    x=fn.with_suffix(f'.{os.getpid()}.tmp');x.write_text(json.dumps(q));x.replace(fn)
    print(a.name(),round(q['wall'],1),round(z,1),round(q['retrieval'],3),match,flush=True)
    return q
def summarize():
    q=[json.loads(p.read_text()) for p in sorted(IDIR.glob('*.json'))]
    t=pd.DataFrame(q);t.to_csv(DV/'spec_inject_blend.csv',index=False)
    print(t[t['mode']=='grid'].groupby('star').agg(n=('flux_after','size'),recover=('found','sum'),low=('after','min'),med=('after','median'),lo=('retrieval','min'),mid=('retrieval','median'),hi=('retrieval','max')).round(3).to_string(),flush=True)
if __name__=='__main__':
    a=list(injections())
    print('sets',len(a),flush=True)
    for item in a[slice(*map(int,sys.argv[1:3])) if len(sys.argv)>1 else slice(None)]:measure(item)
    summarize()

