"""Prediction (not discovery search) on independent surveys, WT 813.
Use the TESS-only posterior subset saved 13 Dec 2026 before accessing the
time series. No adjustment of any model or fixed signal clock in test().
"""
from tic197_ground_data import *
from hip_auxlikelihood import basis,grid,projector,fixed,robust,qnorm
from hip_visit_kernel import Visits
from scipy.special import softmax,logsumexp
from types import SimpleNamespace
from functools import lru_cache
def validate():
    for k in json.loads((D/'prediction_inputs.json').read_text()):
        assert sha(Path(k['path']).read_bytes())==k['sha256']
@lru_cache(None)
def draws():
    validate()
    return pd.read_csv(D/'tess_draws.csv')
@lru_cache(None)
def table():return pd.read_csv(D/'tess_times.csv').set_index('n')
@lru_cache(8)
def raw(src=NG):
    a=wasp(src)if src.startswith('1SWASP')else ngts(src)
    if 'FLAG' not in a:raise ValueError('missing flags')
    if 'HJD'in a:
        t=a.HJD.values;f=a.SYSFLUX.values;e=a.FLUX_ERR.values
        ok=(a.FLAG.values==0)
    else:
        t=2453005.5+a.TMID.values/86400.;f=a.TAMFLUX2.values;e=a.TAMFLUX2_ERR.values
        ok=np.ones(len(t),bool)
    good=ok&np.isfinite(t+f+e)&(e>0.)&(f>0.)
    return pd.DataFrame(dict(hjd=t[good],night=np.floor(t[good]).astype(int),f=f[good],e=e[good])).sort_values('hjd').reset_index(drop=True)
def binseries(a,db=3.,ng=True):
    h=a.hjd.to_numpy()
    if db:
        key=np.floor((h-np.floor(np.min(h)))*(1440./db)).astype(int)
    else:key=np.arange(len(h),dtype=int)
    f=a.f.to_numpy();e=a.e.to_numpy();inv=1./(e*e)
    cnt=np.bincount(key)
    use=cnt>0
    def add(v):return np.bincount(key,v)[use]
    w=add(inv)
    norm=np.median(f)
    y=(add(f*inv)/w-norm)*1.e6/norm
    err=1.e6/(norm*np.sqrt(w))
    tm=add((h-h[0])*inv)/w+h[0]
    t=bjd(tm)
    nn=np.diff(t)<(db*1.7/1440. if db else 10./1440.)
    mad=robust(np.diff(y)[nn])/np.sqrt(2.)if sum(nn)>4 else 0.
    floor=max(mad,0. if ng else 7000.)
    return pd.DataFrame(dict(btjd=t,hjd=tm,y=y,unc=np.maximum(err,floor),reported=err,floor=floor,nobs=cnt[use]))
def getdata(src=NG,db=3.,verbose=False):
    ng=not src.startswith('1SWASP')
    v=raw(src);out=[]
    for n,r in table().iterrows():
        # HJD UTC differs from BJD TDB by much less than the margin
        ta=r.center_btjd+2457000.
        selected=v[(v.hjd-ta).abs()<.24]
        if len(selected)<3:continue
        for night in selected.night.unique():
            a=v[v.night==night]
            if len(a)<13:continue
            b=binseries(a,db if ng else 0.,ng)
            x=b.btjd.values-r.center_btjd
            inside=abs(x)<r.dur_h/48.
            if np.sum(inside)<3 or np.sum(~inside)<10:
                if verbose:print(src,'unused night',night,n,sum(inside),sum(~inside))
                continue
            if verbose:print(src,'used night',night,n,len(a),len(b),sum(inside),sum(~inside),'white',round(b.reported.median(),2),round(b.unc.median(),2),'rms',round(robust(b.y),1),flush=True)
            b=b.assign(offset_day=x,cycle=n,night=night,inside=inside)
            out.append(b)
    return out
def record(b,exp=180.):
    n=int(b.cycle.iloc[0])
    p=float(table().loc[1].center_btjd-table().loc[0].center_btjd)
    t=float(table().loc[n].center_btjd)-p*n
    s=SimpleNamespace(n=len(b),x=b.offset_day.values,t=b.btjd.values,cy=n,ap='independent',sec=n,exptime=exp/86400.)
    return SimpleNamespace(P0=p,E0=t,s=[s],x=s.x,cy=np.full(s.n,s.cy),s2=b.unc.values**2,y=b.y.values,X=basis(s.t))
def models(b,exp=180.,ns=11):
    a=Visits('wt',ns=ns,record=record(b,exp))
    return np.column_stack([a.curve(r.epoch,r.period,r.k,r.b,r.a,r.e,r.om,r.u,r.v)-a.o.y for r in draws().itertuples()])
def compare(b,M,scales,order=1,red='reference'):
    B=np.column_stack([b.y.values,M])
    out=[];ll=[]
    t=b.btjd.values;X=basis(t,order)
    for am,rh in grid(red):
        c,f=projector(t,X,b.unc.values,am,rh)
        mat=f(B)
        y=mat[:,0];m=mat[:,1:]
        v=c-.5*y@y;ll.append(v)
        h=y@m;z=np.sum(m*m,axis=0)
        out.append([v-a*h-.5*a*a*z for a in scales])
    p=logsumexp(np.stack(out),axis=0)-logsumexp(ll)
    profile=M.mean(1)
    k=fixed(t,b.y.values,X,b.unc.values,profile/profile.max(),ref=profile.max()*scales[0],red=red)
    return p,k
def avg(m):return logsumexp(m,axis=-1)-np.log(m.shape[-1])
def test():
    validate()
    rows=[]
    for src,scale in [(NG,.72),(WASP,.68)]:
        scales=[scale,.5,.85,1.]
        d=getdata(src,verbose=True)
        if not d:
            print(src,'no coverage')
            continue
        name='ngts'if src==NG else 'wasp'
        odds=[]
        for b in d:
            M=models(b,exp=180. if name=='ngts' else 30.)
            l,g=compare(b,M,scales)
            odds.append(l)
            n=b.cycle.iloc[0]
            b=b.assign(pred_loss=M.mean(1)*scale)
            b.to_csv(D/f'{name}_{n}_primary.csv',index=False)
            for a,z in zip(scales,avg(l)):
                rows.append(dict(survey=name,cycle=str(n),frac=a,log_gain=z,pred_peak=a*M.mean(1).max(),**g))
            print('TESS-only predictions',n,np.round(avg(l),4),flush=True)
        j=np.sum(odds,axis=0)
        for a,z in zip(scales,avg(j)):
            rows.append(dict(survey=name,cycle='joint',frac=a,log_gain=z))
        print(src,'joint',np.round(avg(j),4),flush=True)
        np.savez_compressed(D/f'{name}_predictive.npz',logratio=np.stack(odds),scales=scales)
    y=pd.DataFrame(rows)
    print(y.round(3).to_string(index=False),flush=True)
    y.to_csv(D/'primary_prediction.csv',index=False)
if __name__=='__main__':test()
