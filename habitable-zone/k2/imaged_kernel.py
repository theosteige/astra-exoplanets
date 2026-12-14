"""Matched-signal fold of one K2 and one or more released TESS visits."""
from types import SimpleNamespace
import numpy as np
import pandas as pd
from search import CAD,mad,phase
from coherent_kernel import kernel,FIELDS,same

TESS=1./180.
STEP=CAD/4.
WIDTHS=(.44,.60,.79,1.,1.24,1.52)
KEEP=22


def template(t,p,center,d,cadence):
    x=phase(t,p,center)
    def area(dt):
        b=np.clip(dt/d+.5,0.,1.);f=.13
        return (np.minimum(b,f)**2-np.maximum(b+f-1.,0.)**2)/(2.*f)+np.maximum(b-f,0.)
    return (area(x+cadence*.5)-area(x-cadence*.5))*d/cadence


def width(r,p):return 1.815*r.r*(p/r.mass)**(1./3.)/24.


def prepare(t,y,cadence,masks=()):
    if len(t)<170:return
    assert len(t)==len(y)and np.all(np.diff(t)>0.)
    keep=np.isfinite(y)
    for period,center,duration in masks:
        keep&=abs(phase(t,period,center))>.72*duration+.5*cadence
    t=t[keep];y=y[keep]
    if len(t)<160:return
    # A broad rolling baseline before local polynomial projection.
    window=2*round(.85/cadence)+1
    y=y-pd.Series(y).rolling(window,center=True,min_periods=5).median().to_numpy()
    links=np.diff(t)<1.6*cadence
    if sum(links)<100:return
    sig=max(8.,mad(np.diff(y)[links])/np.sqrt(2.))
    isolated=(abs(y[1:-1]-.5*(y[2:]+y[:-2]))>8.*sig)&(abs(y[2:]-y[:-2])<2.5*sig)&links[1:]&links[:-1]
    keep=~np.r_[False,isolated,False]
    return SimpleNamespace(t=np.ascontiguousarray(t[keep],float),y=np.ascontiguousarray(y[keep],float),
                           sig=sig,cad=cadence,removed=int(len(keep)-keep.sum()))


def profile(s,d,origin=None):
    if origin is None:origin=s.t[0]
    offset=int(np.round((s.t[0]-origin)/STEP))
    ref=origin+offset*STEP
    n=int(np.round((s.t[-1]-ref)/STEP))+1
    buf=np.zeros((n,4),float)
    status=kernel().filter(s.t.ctypes.data,s.y.ctypes.data,len(s.t),s.sig,ref,n,STEP,d,s.cad,buf.ctypes.data)
    assert status==1
    h,w,area,scatter=buf.T
    good=(area>=.55)&(w>0.)&(scatter<4.5)
    v=np.zeros((n,2),float)
    if good.sum()<120:return offset,v
    w/=max(.96,mad((w*h)[good]))*np.maximum(1.,scatter/1.34)
    v[good,0]=np.clip((w*h)[good],-16.,16.);v[good,1]=w[good]
    assert np.isfinite(v).all()
    return offset,v


def combine(parts,d):
    origin=min(p.t[0]for p in parts)
    chunks=[profile(p,d,origin)for p in parts]
    n=max(a+len(v)for a,v in chunks)
    arr=np.zeros((n,2),float)
    for i,v in chunks:
        sl=arr[i:i+len(v)]
        assert not np.any((sl[:,1]>0.)&(v[:,1]>0.))
        sl[:]=np.where(v[:,1,None]>0.,v,sl)
    return arr,origin+.5*STEP*(len(arr)-1)


def locate(parts,p,e,d):
    hits=[]
    for s in parts:
        _,v=profile(s,d)
        for j in range(int(np.ceil((s.t[0]-e)/p)),int(np.floor((s.t[-1]-e)/p))+1):
            k=int(round((e+j*p-s.t[0])/STEP))
            if 0<=k<len(v)and v[k,1]>0.:hits.append((e+j*p,v[k,0],v[k,1]))
    if not hits:return dict(n=0,z=0.,leave=0.,depth=np.nan)
    t,z,w=np.array(hits).T
    den=w@w;h=z@w
    return dict(n=len(z),z=h/np.sqrt(den),leave=float(np.min((h-z*w)/np.sqrt(den-w*w)))if len(z)>1 else 0.,depth=h/den)


def search(r,left,right,fast=False):
    all_hits=[];sampling=[]
    for a in WIDTHS:
        d=max(1.50*CAD,a*width(r,r.prg))
        lo=max(.88*r.prv,r.prg*(a/1.42)**3,4.)
        hi=min(100.,1.10*r.pem,r.prg*(a/.30)**3)
        if fast:lo=max(lo,31.);hi=min(hi,47.)
        if lo>=hi:continue
        u,t=combine(left,d);v,w=combine(right,d)
        out=np.zeros((4*KEEP,len(FIELDS)),float);counts=np.zeros(3,float)
        status=kernel()(u.ctypes.data,len(u),t,v.ctypes.data,len(v),w,STEP,d,lo,hi,KEEP,out.ctypes.data,counts.ctypes.data)
        assert status==1
        sampling.append(dict(duration=d,lo=lo,hi=hi,tiles=int(counts[0]),pairs=int(counts[1]),tested=int(counts[2])))
        for values in out[out[:,0]>0]:
            hit=dict(zip(FIELDS,values));p=hit['period']
            for k in ('sign','cycles','n','n5','n18','strong'):hit[k]=int(hit[k])
            dr=d/width(r,p);rp=r.r*109.076*np.sqrt(hit['depth']*(1.+r.blend)/1.e6)
            hz=.94*r.prv<=p<=1.08*r.pem
            flag=(hz and hit['z']>=7.25 and min(hit['z5'],hit['z18'])>=2.4 and hit['drop']>=3.1 and
                  hit['chi']<=2.25 and abs(hit['odd'])<3.2 and .32<=dr<=1.32 and rp<=2.75)
            hit.update(radius=rp,ratio=dr,flux=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.)),
                    hz_screen=bool(hz),review=bool(flag))
            all_hits.append(hit)
    final=[]
    for sg in (1,-1):
        for pair in (False,True):
            top=[]
            for v in sorted(all_hits,key=lambda h:-h['rating']):
                if v['sign']!=sg or (v['n']==2)!=pair:continue
                if any(same(v,u)for u in top):continue
                v['order']=len(top)+1;top.append(v)
                if len(top)==24:break
            final+=top
    return final,sampling


def synthetic():
    r=SimpleNamespace(r=.42,mass=.41,prv=28.,prg=40.,pem=106.,lum=.028,blend=.003)
    p=36.27213;e=3044.522;d=.134
    rng=np.random.default_rng(42164)
    sample=[]
    for i,(start,dt,n)in enumerate(((3040.,CAD,3580),(4475.,TESS,4650),(4502.,TESS,4650))):
        t=start+dt*np.arange(n);t=t[rng.random(n)>.046]
        y=rng.normal(0.,315. if i else 160.,len(t))+900.*np.sin(1.71*t)
        y-=980.*template(t,p,e,d,dt)
        sample.append((t,y,dt))
    output=[]
    for sign in (1,-1):
        pieces=[prepare(t,y*sign,dt)for t,y,dt in sample]
        hits,counts=search(r,pieces[:1],pieces[1:],True)
        q=[v for v in hits if v['sign']==sign and abs(v['period']-p)<.0001*p and abs(phase(e,v['period'],v['epoch']))<.35*d]
        print('Mock',sign,len(q),max([h['z']for h in q],default=0.),flush=True)
        if not q:raise RuntimeError('Failed synthetic injection')
        best=max(q,key=lambda h:h['z'])
        output.append(dict(sign=sign,matches=len(q),z=best['z'],score=best['rating'],period=best['period'],review=best['review']))
    assert abs(output[0]['z']-output[1]['z'])<1.e-7
    return output


if __name__=='__main__':synthetic()
