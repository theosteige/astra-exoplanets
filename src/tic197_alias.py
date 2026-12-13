"""Test additional expected events at submultiples of the proposed 39.865 d clock.
Use disjoint photons. Local templates are sensitivity checks, not p-values.
"""
from tic197_train import *
from hip_auxlikelihood import basis,fixed,robust
from hip_phot import transit
from functools import lru_cache
ALL=dict(sorted({**CYC,**test_cycles}.items()))
P=39.8650454862;E=1347.22242385;D=3.46/24.
@lru_cache(None)
def series(s,kind='default'):
    if s in CYC:
        a=local(TIC,s)
        field='PDCSAP_FLUX' if kind=='default' else 'SAP_FLUX'
        t=a['TIME'];f=a[field];er=a[field+'_ERR']
        dilution=1. if kind=='default' else json.loads(cache(TIC,s).with_suffix('.json').read_text())['CROWDSAP']
        exp=1./720.
    else:
        a=qlp(TIC,s)
        field=('DET_FLUX'if 'DET_FLUX' in a else 'KSPSAP_FLUX')if kind=='default' else 'SAP_FLUX'
        t=a['TIME'];f=a[field]
        er=np.ones_like(f)*np.nan
        dilution=.68
        exp=1./(144. if s==28 else 432.)
    good=np.isfinite(t+f)&(f>0)&(a['QUALITY']==0)
    if s in CYC:good&=np.isfinite(er)&(er>0)
    return t[good],f[good],er[good],exp,dilution
def template(x,dur,exp):
    b=.495
    return transit(x,P,.0414,b,dur,.36,.26,exp=exp,n=9)/transit(np.zeros(1),P,.0414,b,dur,.36,.26,n=1)[0]
def window(sec,tc,dur=D,kind='default',full=False):
    t,f,e,exp,dil=series(sec,kind)
    span=np.clip(dur*3.8,.145,.65)
    ids=np.flatnonzero(abs(t-tc)<span)
    if not full:ids=ids[abs(delta(t[ids],P,E))>.65*D]
    if len(ids)<16 or np.min(abs(t[ids]-tc))>.51*dur:return
    segs=np.split(ids,np.flatnonzero(np.diff(t[ids])>max(.15,1.2*dur))+1)
    i=min(segs,key=lambda j:min(abs(t[j]-tc)))
    x=t[i]-tc
    out=abs(x)>.60*dur
    n=np.sum(abs(x)<.5*dur)
    if n<max(3,.20*dur/exp) or out.sum()<14:return
    norm=np.median(f[i][out])
    y=(f[i]/norm-1.)*1.e6/dil
    unc=e[i]*(1.e6/norm/dil)
    if sec not in CYC:
        s=robust(np.diff(y))/np.sqrt(2.)
        if not s>0.:return
        unc=np.full_like(y,s)
    g=template(x,dur,exp)
    b=fixed(t[i],y,basis(t[i]),unc,g,ref=1900.)
    return dict(sec=sec,mid=tc,n=n,dur=dur*24.,fraction=n*exp/dur,exposure=exp*86400,dil=dil,both=(min(x)<-dur*.85 and max(x)>dur*.85),**b)
def check(j,adj=True,kind='default',phase=0.):
    p=P/j;dur=D*j**(-1/3.) if adj else D
    result=[]
    for s in ALL:
        t=series(s,kind)[0]
        for c in range(int(np.ceil((t.min()-E)/p-.2-phase)),int(np.floor((t.max()-E)/p+.2-phase))+1):
            if j>1 and c%j==0 and phase==0.:continue
            v=window(s,E+(c+phase)*p,dur,kind,full=(j==1 and phase==0.))
            if v:result.append(dict(divisor=j,per=p,adj=adj,kind=kind,phase=phase,cycle=c,**v))
    return result
def total(d):
    rows=[]
    for (div,adj,kind,phase),v in d.groupby(['divisor','adj','kind','phase']):
        w=(.5*(v.lo+v.hi))**-2.
        depth=(v.depth@w)/w.sum()
        err=1./np.sqrt(w.sum())
        rows.append(dict(divisor=div,per=P/div,adj=adj,kind=kind,phase=phase,n=len(v),sectors=v.sec.nunique(),both=v.both.sum(),
               nfull=(v.fraction>.8).sum(),depth=depth,error=err,z=depth/err,conditional_loggain=v.delta.sum(),low=v.delta.min(),high=v.delta.max()))
    return pd.DataFrame(rows)
if __name__=='__main__':
    z=[]
    for kind in ['default','sap']:
        z+=check(1,True,kind)
        z+=check(1,True,kind,.50)
        for j in range(2,86):
            z+=check(j,True,kind)
            if j<15:z+=check(j,False,kind)
            if j%10==0:print('step',kind,j,len(z),flush=True)
    d=pd.DataFrame(z);a=total(d)
    d.to_csv(OUT/'alias_events.csv',index=False);a.to_csv(OUT/'aliases.csv',index=False)
    print(a[a.adj&(a.kind=='default')].head(6).round(2).to_string(index=False))
    print(a[(a.divisor>1)&a.adj].groupby('kind').conditional_loggain.max())

