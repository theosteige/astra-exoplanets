"""Pure simulation, no astronomical photometry, for pre-release testing."""
from types import SimpleNamespace as NS
import numpy as np
from serendip_search import CAD,phase,shape,evaluate_study,near

def fake(p,d,mode):
    rng=np.random.default_rng(429811+mode)
    t=2306.+np.arange(3620)*CAD
    keep=(rng.random(len(t))>.05)&~((t>2329.1)&(t<2330.6))
    t=t[keep]
    e=[2317.152,2312.143,2344.092][mode]
    h=shape(phase(t,p,e),d)
    base=300.*np.sin(2.*np.pi*t/11.5)+rng.normal(0.,550.,len(t))-4310.*h
    df=[base+rng.normal(0.,150.,len(t))for j in range(4)]
    r=NS(epic=299999610+mode,tid=12345,train=(5,),r=.252,prv=11.,prg=15.71,pem=51.,
         mass=.234,lum=.006,dur_h=2.,tier='mock',role='discovery',blend=0.)
    if mode==2:r.prv=38.;r.prg=52.;r.pem=168.;r.dur_h=3.9;r.r=.34
    gaps=.5*(t[1:]+t[:-1])[np.diff(t)>1.5*CAD]
    g=np.arange(len(t))
    out=[]
    for sg in (1,-1):
        a=NS(e=r.epic,c=5,fc=(t,sg*df[0]),ss=(t,sg*df[1]),pdc=(t,sg*df[2]),sap=(t,sg*df[3]),
             flags=g*0,breaks=gaps,j=g,k=g,share_sff=g>=0,share_pdc=g>=0)
        v=evaluate_study(a,r)
        q=[x for x in v['tested']if x['sign']==sg and x['screen']and
           ((mode<2 and x['period'] and near(e,p,d,x['epoch'],x['period']))or
            (mode==2 and x['period']is None and abs(x['epoch']-e)<d*.45))]
        if not q:
            print('MOCK INCOMPLETE',mode,sg,[(z['track'],z['epoch'],round(z['min_z'],1),round(z['offset_z'],1),z['radius'],z['screen']) for z in v['tested']][:8],flush=True)
            raise RuntimeError('Failed simulated recovery')
        best=max(q,key=lambda z:z['score'])
        out.append(dict(case=mode,sign=sg,period=p,epoch=e,duration=d,track=best['track'],
                   score=best['score'],estimated=best['epoch'],fit=best['period'],radius=best['radius']))
    for name in ('estimated','radius','score'):
        assert np.isclose(out[0][name],out[1][name],rtol=1.e-8)
    return out

def mock():
    result=[]
    for i,(p,d)in enumerate([(13.655,.072),(42.952,.086),(81.943,.132)]):
        result+=fake(p,d,i)
    return result

if __name__=='__main__':
    for row in mock():print(row)
