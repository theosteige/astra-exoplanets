"""No observations. Check equal-sign behavior for short and ordinary events."""
from types import SimpleNamespace as NS
import numpy as np
from triplet_fast import CAD,phase,shape,evaluate,near
from serendip_mock import mock as standard

def compact(p,d,mode):
    rng=np.random.default_rng(612115+mode)
    t=2306.+np.arange(3500)*CAD
    keep=(rng.random(len(t))>.055)&~((t>2329.1)&(t<2330.6))
    t=t[keep]
    e=[2309.014,2311.071,2315.241][mode]
    h=shape(phase(t,p,e),d)
    base=850.*np.sin(2.*np.pi*t/3.45)+rng.normal(0.,950.,len(t))-8250.*h
    df=[base+rng.normal(0.,350.,len(t))for j in range(4)]
    r=NS(epic=299999610+mode,tid=12345,train=(5,),r=.114,prv=3.20,prg=5.26,pem=18.41,
         mass=.090,lum=.00065,dur_h=.80,tier='late_M',role='discovery',blend=.30)
    gaps=.5*(t[1:]+t[:-1])[np.diff(t)>1.5*CAD]
    g=np.arange(len(t));out=[]
    for sg in (1,-1):
        a=NS(e=r.epic,c=5,fc=(t,sg*df[0]),ss=(t,sg*df[1]),pdc=(t,sg*df[2]),sap=(t,sg*df[3]),
             flags=g*0,breaks=gaps,j=g,k=g,share_sff=g>=0,share_pdc=g>=0)
        v=evaluate(a,r)
        q=[x for x in v['tested']if x['sign']==sg and x['screen']and near(e,p,d,x['epoch'],x['period'])]
        if not q:
            print('MOCK INCOMPLETE',mode,sg,[(z['track'],z['epoch'],z['period'],z['min_z'],z['offset_z'],z['radius'],z['screen']) for z in v['tested']][:6],flush=True)
            raise RuntimeError('Failed simulated recovery')
        best=max(q,key=lambda z:z['score'])
        out.append(dict(case=3+mode,sign=sg,period=p,epoch=e,duration=d,track=best['track'],
                   score=best['score'],estimated=best['epoch'],fit=best['period'],radius=best['radius']))
    for name in ('estimated','radius','score'):
        assert np.isclose(out[0][name],out[1][name],rtol=1.e-8)
    return out

def mock():
    out=standard()
    for j,(p,v)in enumerate(((4.9967,.80),(6.1247,1.35),(12.2351,2.1))):
        out+=compact(p,CAD*v,j)
    return out
if __name__=='__main__':
    for row in mock():print(row)
