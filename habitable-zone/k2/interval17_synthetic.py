"""End-to-end symmetry, shear and missing-window checks before any target use."""
from interval17_score import *
from interval17_plan import models
from interval17_guard import R,write,rows,sha
import time
def produce():
    out=[]
    for e,q in models().items():
        t=np.arange(q.nominal_start+.8,q.nominal_end-.8,CAD)
        k=np.arange(len(t));k0=(k%13==6)
        sig=320.;noise0=np.random.default_rng(e).normal(0.,sig,len(t))
        dt=.8*q.sigma;dt0=float(q.dt[np.argmin(abs(q.dt-dt))])
        c=expected(q,[dt0])[0];h=shape(t[None,:]-c[:,None],q.duration)
        impulse=np.zeros_like(t);impulse[np.argmin(abs(t[None,:]-c[1:4,None]),axis=1)]=q.duration*.865/CAD
        for typ in ('blank','standard','point','two','one','band','opposite'):
            signal=h.sum(axis=0);marks=np.array([]);cut=np.ones(len(t),bool)
            if typ=='blank':signal=0.
            if typ=='point':signal=impulse
            if typ in ('one','two'):cut&=abs(t-c[1])>.55
            if typ=='one':cut&=abs(t-c[2])>.55
            if typ=='band':marks=c[[1,3]]
            if typ=='opposite':signal=h[2]-h[1]-h[3]
            for polarity in [1,-1]:
                f=polarity*(noise0-q.depth*signal)
                s=polarity*(1.20*noise0-.89*q.depth*signal)
                mock=NS(t=t[cut],f=f[cut],s=s[cut],reset=np.array([]),marks=marks,flags=np.zeros(sum(cut),int),meta={'usable':True})
                result=evaluate(prep(mock),q)
                for (v,_),g in result:
                    out.append(dict(epic=e,case=typ,polarity=polarity,index_injected=dt0,**v))
                    if v['sign']!=polarity:
                        assert not v['supported']
                        continue
                    if typ in ('standard','two'):
                        assert v['supported']and abs(v['shift']-dt0)<=CAD
                    if typ in ('one','band'):assert not v['local_pass']
                    if typ in ('point','opposite','blank'):assert not v['local_pass'],v
    for i in range(0,len(out),4):
        for j in [0,1]:
            a,b=out[i+j],out[i+3-j]
            for key in a:
                if key not in ('sign','polarity'):assert a[key]==b[key],(key,a[key],b[key])
    write(R/'revised.csv',out)
    print('Signed synthetic cases',len(out),'passing',sum(v['supported']for v in out))
if __name__=='__main__':produce()
