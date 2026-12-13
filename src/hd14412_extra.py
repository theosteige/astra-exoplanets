"""Test separately identified Q=32768 windows without changing the selection."""
from hd14412_fit import *
from multi_residual import joint,getcurve
from hip_auxlikelihood import fixed,projector
from scipy.special import logsumexp
import time,json
EX=[(3,0),(30,15),(97,53),(97,54),(105,59),(107,60),(108,61)]
def blind():
    p,e,h,d,label=params[0]
    return SimpleNamespace(period=p,epoch=e,hours=h,days=h/24.,depth=d)
def profile(m,model='box'):
    rows=[];groups=[]
    for source in ['pdc','sap']:
        for deg in [1,2]:
            for w0 in [3.,1.9,4.2]:
                L={};omitted=[]
                for s,n in EX:
                    v=copy(lc(T,s,source))
                    extra=n in (53,59)
                    if extra:v.ok=v.valid&((v.qual&~32768)==0)
                    c=m.epoch+n*m.period
                    w=vis(v,T,c,m.days,n,degree=deg,width=w0,fac=0.,binwin=1)
                    if not w:
                        omitted.append((s,n));continue
                    g=signal(w)if model=='box' else template(m,w.x,w.dt)
                    w.g=g
                    z=fixed(w.x,w.y,w.X,w.err,g,ref=m.depth)
                    rows.append(dict(s=s,cy=n,mid=c,model=model,src=source,degree=deg,width=w0,extra=extra,n=w.n,nin=w.inside,flags=w.flagcount,
                              left=w.left,right=w.right,**z))
                    L[n]=getcurve(w)
                if w0==3.and deg==1:print(source,model,'omitted',omitted,flush=True)
                for key,sel in [('orig',[0,15,54,60,61]),('test',[53,59]),('early',[0,15]),('late',[54,60,61]),('all',list(L))]:
                    views=[L[i]for i in sel if i in L]
                    if views:
                        groups.append(dict(model=model,src=source,degree=deg,width=w0,tag=key,**joint(views,m.depth)))
    a=pd.DataFrame(rows);b=pd.DataFrame(groups)
    a.to_csv(HOME/f'profiles_{model}.csv',index=False);b.to_csv(HOME/f'depths_{model}.csv',index=False)
    print(a.query('degree==1 and width==3')[['s','cy','src','n','nin','flags','depth','lo','hi','delta']].round(3).to_string(index=False),flush=True)
    print(b.query('degree==1 and width==3')[['src','tag','n','joint_dep','joint_se','z','atref']].round(3).to_string(index=False),flush=True)
def coverage():
    for s,n in EX:
        m=blind()
        for typ in ['sap','pdc']:
            v=lc(T,s,typ)
            q=abs(v.t-m.epoch-n*m.period)<.5*m.days
            print(s,n,typ,int(q.sum()),v.valid[q].sum(),np.unique(v.qual[q],return_counts=True),flush=True)
def forecast():
    f=HOME/'forecast.json'
    if not f.exists():
        paths=list(sorted(HOME.glob('j0_main*.parquet')))
        assert len(paths)==3
        a=samples()
        j=dict(time=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),files={str(k):sha(k.read_bytes())for k in paths+[HOME/'precheck.json',Path(__file__)]},times={str(i):list(values(a.epoch+i*a.period))for _,i in EX})
        save(f,json.dumps(j,indent=1).encode())
    return json.loads(f.read_text())
def predictions(n=2048,seed=781672):
    forecast()
    rng=np.random.default_rng(seed)
    X=samples();a=X.iloc[rng.integers(len(X),size=n)]
    rows=[]
    for src in ['pdc','sap']:
        scores=[]
        for s,cy in [(97,53),(105,59)]:
            v=copy(lc(T,s,src));v.ok=v.valid&((v.qual&~32768)==0)
            m=body(0);w=vis(v,T,m.epoch+cy*m.period,m.days,cy,fac=0.)
            if w is None:continue
            g=np.column_stack([template(m,w.t-m.epoch-m.period*cy,w.dt)*m.depth for m in a.itertuples()])
            null=w.y[:,None]
            y=np.column_stack([null,null+g])
            A=[]
            for amp,rho in grid():
                c,F=projector(w.x,w.X,w.err,amp,rho)
                A.append(c-.5*np.sum(F(y)**2,axis=0))
            L=logsumexp(A,axis=0);z=L[1:]-L[0];scores.append(z)
            rows.append(dict(src=src,cy=cy,gain=logsumexp(z)-np.log(len(z)),median=np.median(z),frac=(z>0.).mean()))
        if scores:
            z=np.sum(scores,axis=0)
            rows.append(dict(src=src,cy=-1,gain=logsumexp(z)-np.log(len(z)),median=np.median(z),frac=(z>0.).mean()))
    a=pd.DataFrame(rows);a.to_csv(HOME/'predictions.csv',index=False)
    print(a.round(4).to_string(index=False))
if __name__=='__main__':
    for k in sys.argv[1:]:
        if k=='seal':print(forecast()['times'])
        if k=='box':profile(blind())
        if k=='phase':profile(body(0),'limb')
        if k=='pred':predictions()
        if k=='coverage':coverage()
