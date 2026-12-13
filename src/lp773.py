"""Check rejected windows for LP 773-43 at the prewritten periods."""
from short_check import *
from hip_auxlikelihood import basis,projector,grid,robust,fixed
from scipy.special import logsumexp
T=279401333
PT=R/'lp773';PT.mkdir(exist_ok=True)
P=12.7740040083015;E=1421.42169497775;D=.05494195272387742
VALID={108:4096,109:16384}
def lock():
    z=pd.read_csv(f'results/periods/main/{T}.csv')
    a=z[z.sign==1].iloc[:5]
    preds=[]
    for tag,p,e,d,ref in [('base',P,E,D,4000.),('deep',P,E,.039455,6500.),('triple',3.*P,E,.039455,6500.)]+[
        ('p'+str(int(r.rank)),r.period,r.t0,r.dur,r.depth*1.e6)for r in a.itertuples()]:
        for s,flag in VALID.items():
            with np.load(cache(T,s))as h:t,q=h['TIME'],h['QUALITY']
            for k in range(int(np.ceil((np.nanmin(t)-e)/p)),int(np.floor((np.nanmax(t)-e)/p))+1):
                mid=e+p*k
                u=abs(t-mid)<.5*d
                if sum(u&((q&flag)!=0))<5:continue
                preds.append(dict(tic=T,tag=tag,p=p,e=e,d=d,ref=ref,s=s,k=k,mid=mid,flag=flag,n=sum(u),good=sum(u&(q==0)),flagged=sum(u&(q==flag))))
    dest=PT/'clock.csv'
    if dest.exists():raise FileExistsError(dest)
    a=pd.DataFrame(preds);a.to_csv(dest,index=False)
    paths=['reports/lp773.md','src/lp773.py',str(dest),f'results/periods/main/{T}.csv']+[str(cache(T,s))for s in VALID]
    save(PT/'seal.json',json.dumps(dict(date=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),hashes={f:sha(Path(f).read_bytes())for f in paths}),indent=2).encode())
    print(a[['tag','s','k','mid','ref','flag','good','flagged']].round(5).to_string(index=False))
def records():
    stamp=json.loads((PT/'seal.json').read_text())
    for f,k in stamp['hashes'].items():assert sha(Path(f).read_bytes())==k
    return pd.read_csv(PT/'clock.csv')
def sap(s):
    with np.load(cache(T,s))as f:d=dict(f)
    h=json.loads(cache(T,s).with_suffix('.json').read_text())
    return d,h
def fit(x,y,sig,g,ref,degree,extra=None):
    X=basis(x,degree)
    if extra is not None:X=np.column_stack([X,extra])
    rows=[]
    for a,r in grid('broad'):
        c,f=projector(x,X,sig,a,r)
        z,h=f(np.column_stack([y,g])).T
        rows.append([c-.5*z@z,-h@z,h@h])
    v,u,w=np.array(rows).T
    result,z=fixed(x,y,X,sig,g,ref=ref,red='broad',out=True)
    score=logsumexp(v+u*ref-.5*w*ref**2)-logsumexp(v)
    assert abs(result['delta']-score)<1.e-6
    return result,z
def evaluate(r,src='SAP_FLUX',degree=1,span=.5):
    d,h=sap(r.s)
    x=d['TIME']-r.mid;f=d[src].astype(float);e=d[src+'_ERR'].astype(float)
    qual=d['QUALITY']
    q=np.isfinite(f+e+x)&(f>0)&(e>0)&(abs(x)<span)&((qual==r.flag)|(qual==0))
    row=dict(**r._asdict(),src=src,degree=degree,span=span,count=sum(q),inside=sum(q&(abs(x)<r.d*.50)))
    if sum(q)<60 or row['inside']<8:return row
    x=x[q];f=f[q];e=e[q]
    oot=abs(x)>max(.079,.92*r.d)
    if sum(oot)<22:return row
    med=np.median(f[oot]);k=h['CROWDSAP']if src=='SAP_FLUX'else 1.
    y=(f/med-1.)*1.e6/k;sig=e/med*1.e6/k
    use=oot[:-1]&oot[1:]&(np.diff(x)<.002)
    noise=robust(np.diff(y)[use])/np.sqrt(2.)
    if not noise>0.:return row
    sig*=max(.85,noise/np.median(sig))
    g=trapezoid((x[:,None]+np.linspace(-.48,.48,11)*h['TIMEDEL'])/r.d).mean(axis=1)
    result,z=fit(x,y,sig,g,r.ref,degree)
    row.update(result);row['mean_flux']=med;row['rms']=robust(y)
    if degree==1 and span==.5:
        a=pd.DataFrame(dict(t=x+r.mid,minutes=x*1440.,y=y,base_removed=z,err=sig,model=-r.ref*g,quality=qual[q]))
        for k in ['SAP_BKG','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2']:a[k]=d[k][q]
        a.to_csv(PT/f'{r.tag}_{r.k}_{src}.csv',index=False)
    return row
def test():
    a=records()
    rows=[]
    for r in a.itertuples(index=False):
        for src in ['SAP_FLUX','PDCSAP_FLUX']:
            for order,span in [(1,.5),(2,.5),(1,.26)]:rows.append(evaluate(r,src,order,span))
    d=pd.DataFrame(rows);d.to_csv(PT/'check.csv',index=False)
    z=d[(d.src=='SAP_FLUX')&(d.degree==1)&(d.span==.5)]
    print(z[[k for k in 'tag s k mid count inside ref depth lo hi delta red_rms white'.split() if k in z]].round(3).to_string(index=False))
    if 'delta'in d:print('joint',z.groupby('tag').delta.sum(min_count=1).round(3).to_dict())
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='lock':lock()
        if arg=='test':test()

