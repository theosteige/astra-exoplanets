"""Signed multi-event fold and integer-cycle fit to isolated opposite-arm dips."""
from types import SimpleNamespace
import numpy as np
from scipy.signal import find_peaks
from coherent_kernel import kernel as broad,base,shape,CAD,STEP,mad,phase
from singlefold_kernel import kernel as dense,KEYS,same

WIDTHS=(.44,.61,.81,1.045,1.35,1.68)
KEEP=14


def centers(first,last,p,e):
    return e+p*np.arange(int(np.ceil((first-e)/p)),int(np.floor((last-e)/p))+1)


def calibrated(sequences,d):
    start=sequences[0][0][0]
    size=int(round((sequences[1][0][-1]-start)/STEP))+1
    values=np.zeros((size,2),float)
    for t,y,sigma,_ in sequences:
        buf=np.zeros((size,4),float)
        fn=broad().filter
        assert fn(t.ctypes.data,y.ctypes.data,len(t),sigma,start,size,STEP,d,CAD,buf.ctypes.data)==1
        depth,w,support,scatter=buf.T
        valid=w>0
        if valid.sum()<100:return None
        penalty=max(.96,mad((depth*w)[valid]))*np.maximum(1.,scatter/1.34)
        w/=penalty
        ok=valid&(support>.52)&(scatter<4.5)
        assert not (values[ok,1]>0).any()
        values[ok,0]=np.clip(depth[ok]*w[ok],-8.,8.)
        values[ok,1]=w[ok]
    assert np.isfinite(values).all()
    return values


def duos(u,start,d,lo,hi,left,right):
    # One observed feature on either side. Enumerate every integer cycle
    # count admitting an interior forecast and no third supported epoch.
    split=int(np.rint(((left+right)/2-start)/STEP))
    candidates=[];pairs=0;tested=0
    for sign in (1,-1):
        z=sign*u[:,0]
        peaks=find_peaks(z,height=3.1,distance=max(1,int(np.ceil(.8*d/STEP))))[0]
        peaks=peaks[np.argsort(-z[peaks],kind='stable')]
        a=peaks[peaks<split][:16];b=peaks[peaks>split][:16]
        for i in a:
            for j in b:
                pairs+=1
                delta=(j-i)*STEP
                for m in range(max(2,int(np.ceil(delta/hi))),int(np.floor(delta/lo))+1):
                    p=delta/m;e=start+i*STEP;tested+=1
                    if not len(centers(left+d,right-d,p,e)):continue
                    eta=centers(start,start+(len(u)-1)*STEP,p,e)
                    ix=np.rint((eta-start)/STEP).astype(int)
                    if np.count_nonzero(u[ix,1])!=2:continue
                    w=u[[i,j],1];s=z[[i,j]]
                    err=(w@w)**-.5
                    mes=(s@w)*err
                    chi=np.sqrt(max(0.,s@s-mes*mes))
                    weak=min(s)
                    rating=.61*mes+.39*weak-.9*max(0.,chi-1.32)
                    if rating<3.3:continue
                    odd=(s[0]/w[0]-s[1]/w[1])/np.linalg.norm(1/w) if m%2 else np.nan
                    row=(rating,p,e,d,sign,mes,2,weak,chi,odd,max(s),weak,mes*err,err,m,2)
                    candidates.append(dict(zip(KEYS,row)))
    return candidates,pairs,tested


def search(arms,r,inventory):
    seq=[base(*block)for block in arms]
    if any(v is None or len(v[0])<=100 for v in seq):return [],[]
    start=seq[0][0][0];end=seq[1][0][-1]
    left,right=inventory['left'],inventory['right']
    assert seq[0][0][-1]<left and seq[1][0][0]>right
    control=r.role=='masked_control'
    low=1.24 if control else max(2.5,.88*r.prv)
    upper=1.07*r.pem
    seen=set();hits=[];stats=[]
    for width in ((.28,.36)+WIDTHS if control else WIDTHS):
        d=max(1.5*CAD,width*r.dur_h/24.)
        if d in seen:continue
        seen.add(d)
        lo=max(low,r.prg*(24*d/(1.48*r.dur_h))**3)
        hi=min(upper,r.prg*(24*d/(.28*r.dur_h))**3,.50001*(end-start))
        if hi<=lo:continue
        u=calibrated(seq,d)
        if u is None:continue
        t=start+STEP*np.arange(len(u))
        assert not np.any(u[(t>=left)&(t<right),1])
        buf=np.zeros((2*KEEP,len(KEYS)),float)
        counters=np.zeros(3,float)
        assert dense()(u.ctypes.data,len(u),start,STEP,d,lo,hi,KEEP,buf.ctypes.data,counters.ctypes.data)==1
        many=[dict(zip(KEYS,line))for line in buf[buf[:,0]>0]]
        pair,ncomb,nclock=duos(u,start,d,lo,hi,left,right)
        stats.append(dict(duration=d,lo=lo,hi=hi,periods=int(counters[0]),phases=int(counters[1]),
                          many_tested=int(counters[2]),many_kept=len(many),pairs=ncomb,
                          pair_tested=nclock,pair_kept=len(pair)))
        for v in many+pair:
            for field in ('sign','n','cycles','strong'):v[field]=int(v[field])
            p=v['period'];e=v['epoch'];last=e+p*v['cycles']
            forecasts=centers(left+d,right-d,p,e)
            v.update(mode='many' if v['n']>2 else 'pair',first=e,last=last,n_forecast=len(forecasts),
                     first_forecast=forecasts[0]if len(forecasts)else np.nan,arms=(e<left and last>right),
                     ratio=24*d/r.dur_h/(p/r.prg)**(1./3.),flux=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.)),
                     radius=r.r*109.076*np.sqrt(v['depth']*1.e-6))
            hits.append(v)
    out=[]
    for mode in ('many','pair'):
        for sign in (1,-1):
            keep=[]
            for v in sorted(hits,key=lambda q:(-q['rating'],q['period'],q['epoch'])):
                if v['mode']!=mode or v['sign']!=sign or any(same(v,q)for q in keep):continue
                v['rank']=len(keep)+1
                keep.append(v)
                if len(keep)>=KEEP:break
            out.extend(keep)
    return out,stats


def matching(hit,p,e,d):
    return abs(hit['period']-p)*hit['cycles']<=.78*d and all(abs(phase(hit[k],p,e))<.62*d for k in ('first','last'))


def mock():
    r=SimpleNamespace(role='discovery',r=.31,prv=6.,prg=16.,pem=66.,dur_h=2.2,mass=.29,lum=.01)
    rng=np.random.default_rng(74862)
    start=2301.;left,right=start+28.,start+47.
    t=start+np.arange(3750)*CAD
    t=t[(rng.random(len(t))>.045)&((t<left-.3)|(t>right+.3))]
    inv=dict(left=left,right=right)
    results=[]
    for p,e,d,mode in ((8.3351,start+38.42,.068,'many'),(16.1142,start+35.29,.078,'many'),
                       (27.647,start+37.966,.094,'pair')):
        y=rng.normal(0.,475.,len(t))+441.*np.sin(2*np.pi*t/13.111)-1660.*shape(phase(t,p,e),d)
        for sign in (1,-1):
            hits,s=search([(t[m],sign*y[m])for m in (t<left,t>right)],r,inv)
            good=[v for v in hits if v['sign']==sign and v['mode']==mode and matching(v,p,e,d)]
            assert good,(p,sign,[(q['period'],q['rating'])for q in hits if q['sign']==sign][:4])
            top=good[0]
            results.append(dict(period=p,mode=mode,sign=sign,fit=top['period'],score=top['rating'],
                                rank=top['rank'],forecasts=top['n_forecast']))
    for a,b in zip(results[::2],results[1::2]):
        assert all(np.isclose(a[k],b[k],rtol=1.e-9,atol=1.e-11)for k in ('fit','score','rank','forecasts'))
    return results


if __name__=='__main__':
    import time
    dense();broad();start=time.monotonic()
    for v in mock():print(v)
    print('seconds per mock',(time.monotonic()-start)/6)
