"""Mixed-cadence ephemerides on discovery sectors, with exact source guards."""
from mixed_review import ms,hf,np,pd,spec,events,mad,measure,Path,sys,hashlib,json
from local_clock import blocks,fit,stamp,REPORT,sha
from types import SimpleNamespace
from functools import lru_cache
import math
ROOT=REPORT.parent
def dump(p,o):
    text=json.dumps(o,indent=2,allow_nan=False)+'\n'
    if p.exists():assert text==p.read_text(),str(p)
    else:p.write_text(text)
@lru_cache(None)
def roster():
    stars,v=hf.check_inputs()
    return {r.tic:r for r in stars.itertuples(index=False)}
def origins(data):
    return hashlib.sha256('\n'.join(m['sha256']for m,*_ in data).encode()).hexdigest()
def discovery(tic):
    r=roster()[tic];X=ms.records(r)
    absent=set(map(int,(r.reserve+' '+r.ffi_test).split()))
    assert not {m['SECTOR']for m,*_ in X}&absent
    z=pd.read_csv(ms.BOTH/f'{tic}.csv.gz')
    assert set(z.sources)=={origins(X)}
    return r,X,z
def windows(data,pred,col=2,degree=1,narrow=False):
    p=pred['period'];b=pred['btjd'];tau=pred['hours']/24.
    res=[]
    for v in data:
        m,t=v[:2];f=np.asarray(v[col],float);e=v[4]/86400.
        if len(e)<220:continue
        cad=float(np.median(e));step=np.diff(t)<1.6*cad
        white=max(1.e-10,mad(np.diff(f)[step])*.7071)
        for j in range(math.ceil((t[0]-b-.5*tau)/p),math.floor((t[-1]-b+.5*tau)/p)+1):
            tc=b+j*p
            mask=abs(t-tc)<3.3*tau
            if sum(mask)<10:continue
            u=blocks(t[mask],f[mask],np.full(sum(mask),.83*white),e[mask]/cad,tc,tau,cad,degree,narrow)
            if not u:continue
            u.update(tc=tc,cycle=j,sec=m['SECTOR'],kind=m.get('kind','spoc2'),sha256=m['sha256'],url=m['url'])
            res.append(u)
    return res
def seed(k):
    return dict(btjd=k.T,period=k.P,hours=k.D*24*1.12,sign=int(k.sign),depth_ppm=abs(k.depth),kind=k.kind,rank=int(k.rank))
def characterize(tic,sign,rank,kind,out,label,deep=True):
    r,X,z=discovery(tic)
    u=z[(z.sign==sign)&(z['rank']==rank)&(z.kind==kind)]
    assert len(u)==1
    pred=seed(next(u.itertuples(index=False)))
    p=out/str(tic)/label;p.mkdir(exist_ok=True,parents=True)
    print(tic,label,'initial',pred,flush=True);dump(p/'seed.json',pred)
    results=[]
    modes=[('primary',2,1,False,16 if deep else 14)]
    if deep:modes+=[('aperture',3,1,False,14),('short',2,2,True,14)]
    for tag,c,k,n,power in modes:
        slots=windows(X,pred,c,k,n)
        m,draw=fit(pred,slots,tic,power)
        if not m:continue
        dump(p/(tag+'.json'),m)
        b,period,h,ing,dep=[v[2]for v in m['summary'].values()]
        info=dict(tic=tic,label=label,model=tag,btjd=b,period=period,hours=h,ingress=ing,depth_ppm=dep,log_ratio=m['local_log_mean_ratio'],peak=m['peak_lnL'],ess=m['ess'],n=len(slots))
        print('fit',tag,*[round(float(v),6)for v in list(info.values())[3:]],flush=True);results.append(info)
        if tag=='primary':
            draw.to_csv(p/'draws.csv',index=False)
            E=events(spec(X),period,b,h/24.)
            pd.DataFrame(E).to_csv(p/'events.csv',index=False)
            nxt={k:measure(E,k,sign)for k in ['p','s','q']}
            print('measured',[(k,round(t.get('z',0),2),round(t.get('chi',0),2))for k,t in nxt.items()],flush=True)
    return results
def batch(name,scenarios):
    out=REPORT/name;out.mkdir(exist_ok=True,parents=True)
    assert not (out/'seal.json').exists()
    allrows=[]
    for tic,items in scenarios.items():
        for label,(sg,rank,kind,deep)in items.items():
            allrows+=characterize(int(tic),sg,rank,kind,out,label,deep)
    pd.DataFrame(allrows).to_csv(out/'morphology.csv',index=False)
if __name__=='__main__':
    if sys.argv[1]=='first':
        batch('tic423840582',{423840582:{'shortP':(1,2,'multi',True),'longP':(1,1,'multi',True),'bright':(-1,1,'multi',True)}})
    else:batch(sys.argv[1],json.loads(Path(sys.argv[2]).read_bytes()))
