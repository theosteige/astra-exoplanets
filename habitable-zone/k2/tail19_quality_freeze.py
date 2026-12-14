"""Check the secondary quality gate on synthetic rejections, then freeze."""
from types import SimpleNamespace as N
from pathlib import Path
import json
import numpy as np
from acquire import sha,stamp
from tail19_quality import ROOT,PARENT,regular,calibrate,phase,shape,CAD,allow,pin


def mock():
    r=N(epic=123456794,tid=999999999,role='discovery',train=(12,),prv=15.,prg=22.,pem=64.,
        r=.33,mass=.31,dur_h=2.70,lum=.012)
    t=2904.+np.arange(3500)*CAD
    rng=np.random.default_rng(433118)
    f=rng.normal(0.,360.,len(t))
    y=f+rng.normal(0.,120.,len(t))
    q=np.zeros(len(t),int);q[[10,20]]=1<<22;q[21]=1<<24
    f[50]=160000.;f[51]=-165000.
    f[105]=7000.;y[109]=-7300.
    good=np.arange(len(t))!=90
    a=[(12,t,f,360.,t[22::12],q)];b=[(12,t[good],y[good],390.)]
    z,m=regular(r,a,b)
    assert m['retained']==len(t)-7 and m['large']==2 and m['discordant']==4
    before=z[0][0]
    z2,_=regular(r,[(12,t,-f,360.,t[22::12],q)],[(12,t[good],-y[good],390.)])
    np.testing.assert_equal(before,z2[0][0]);np.testing.assert_equal(z[0][1],-z2[0][1])
    simulations=list(calibrate(r,a,b))
    assert len(simulations)==2
    return m,simulations


def main():
    sample,sim=mock()
    pin(ROOT/'mock.json',(json.dumps(dict(sample=sample,injection=sim),indent=2,
                           default=lambda x:x.item())+'\n').encode())
    items=[Path('tail19_quality.py'),Path('tail19_quality_freeze.py'),ROOT/'PROTOCOL.md',
           ROOT/'mock.json',Path('design/tail19/split.json')]
    f=ROOT/'lock.json'
    when=json.loads(f.read_bytes())['utc']if f.is_file()else stamp()
    info=dict(utc=when,parent=PARENT,files={str(k):sha(k.read_bytes())for k in items},
              scope='Exploratory matching and extreme-outlier gate on the original signed discovery observations, no additional data.')
    pin(f,(json.dumps(info,indent=2)+'\n').encode());seal=sha(f.read_bytes())
    print('Verified',len(allow(seal)),'existing pairs.',seal)


if __name__=='__main__':main()
