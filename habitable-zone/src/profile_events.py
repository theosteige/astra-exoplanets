"""Event-level consistency screen. Never use a second reduction of the same photons as confirmation."""
from find import *
import gzip,csv
from types import SimpleNamespace
from scipy.linalg import cholesky,solve_triangular
def template(x,ramp=.14,exposure=0.):
    def trap(v):return np.clip((.50-abs(v))/ramp,0.,1.)
    if exposure==0:return trap(x)
    return np.mean([trap(x+exposure*(j-2)/5) for j in range(5)],axis=0)
def visit(x,y,n,d,deg=1,bound=2.75):
    sel=(abs(x)<bound)&np.isfinite(y)&(n>0)
    t=x[sel];f=y[sel];w=n[sel]/4
    keep=(abs(t)>.70);it=abs(t)<.48
    if min(sum(t<-.7),sum(t>.7))<5 or np.sum(w[it])<max(2.2,d*180*.24):return None
    z=(f/np.median(f)-1)*1.e6
    b=np.vander(t,deg+1,increasing=True)
    sig=max(mad(np.diff(z))*.707,10.)
    om=keep*w
    g=template(t,exposure=(1./180)/d)
    for _ in range(3):
        a=np.linalg.lstsq(b*om[:,None],z*om,rcond=None)[0]
        v=z-b@a
        sig=max(sig,mad(v[keep]))
        om=np.sqrt(keep*w)*np.clip(1-(v/sig/4.25)**2,0.,1.)
    # Diagnostic depth, raw scatter and local red-noise variance using a white +
    # correlated component from off-event residuals only. A short broad dip may
    # be poorly constrained if the shoulders sit on a flare or step.
    if np.sum(om)<7:return None
    white=max(10.,mad(np.diff(v))*.707)
    sig=max(white,mad(v[keep]))
    fl=abs(v)/white
    peak=np.max(fl[keep])
    ww=w*np.where(keep,np.clip(1.-(fl/7)**2,0.,1.)**2,1.)
    su=ww>0
    if min(np.sum(su&(t<-.70)),np.sum(su&(t>.70)))<3:return None
    q=np.column_stack((b,-g))
    wq=ww[:,None]*q
    try:
        cov=np.linalg.inv(q.T@wq)
    except np.linalg.LinAlgError:return None
    beta=cov@(wq.T@z)
    dep=beta[-1];err=max(cov[-1,-1],1e-10)**.5*white
    trend=b@beta[:-1]
    resid=z-q@beta
    # Compare average shoulder residual over blocks of 0.45 duration
    j=np.floor((t+2.75)/.45).astype(int);k=keep&su
    den=np.bincount(j[k],ww[k]);u=den>max(.15*d*180,1.)
    if sum(u)>=4:
        means=np.bincount(j[k],weights=(ww*resid)[k])[u]/den[u]
        red=max(0.,mad(means)**2-white**2/np.median(den[u]))**.5
    else:red=max(0.,sig**2-white**2)**.5
    tot=np.hypot(err,.82*red)
    return dict(dep=dep,err=tot,z=dep/tot,white=white,red=red,sig=sig,peak=peak,rawz=dep/err,med=-np.median((z-trend)[it]),
                cov=min(1.,sum(w[it])/(d*.96*180)),slope=beta[1],wrms=np.sqrt(np.mean(resid[it]**2))/white,
                n=int(np.sum(it)),maxpos=max((z-trend)[it])/white,minneg=min((z-trend)[it])/white)
def extract(parts,p,t0,d,deg=1,bound=2.75,channels=('pdc','sap')):
    rows=[]
    for m,t,f,s,n in parts:
        if len(t)<20:continue
        first=int(np.ceil((t.min()-t0-.5*d)/p))
        last=int(np.floor((t.max()-t0+.5*d)/p))
        for j in range(first,last+1):
            c=t0+j*p
            sl=slice(*np.searchsorted(t,[c-(bound+.1)*d,c+(bound+.1)*d]))
            x=(t[sl]-c)/d
            for name,arr in [('pdc',f),('sap',s)]:
                if name not in channels:continue
                u=visit(x,arr[sl],n[sl],d,deg=deg,bound=bound)
                if u is None:continue
                rows.append(dict(sec=m['SECTOR'],cycle=j,tc=c,series=name,**u))
    return rows
def measure(rows,kind,sign):
    z=[x for x in rows if x['series']==kind]
    if not z:return {}
    n=len(z);y=np.array([r['dep'] for r in z])*sign
    w=np.array([r['err']**-2 for r in z]);sw=w.sum()
    zz=y*np.sqrt(w); pg=w@y/sw
    chi=float(w@((y-pg)**2)/max(1,n-1))
    eff=pg*np.sqrt(sw)
    i=np.argmax(zz)
    after=(w@y-w[i]*y[i])/np.sqrt(max(sw-w[i],1.e-14)) if n>1 else 0.
    v=dict(n=n,z=eff,depth=pg,err=1/np.sqrt(sw),drop=after,chi=chi,worst=min(zz),maxz=max(zz),n2=int(sum(zz>2.)),wn=max(w)/sw,
           npos=int(sum(zz>0)),nm=int(sum(r['med']*sign>0 for r in z)),cov=np.mean([r['cov'] for r in z]),
           peak=max(r['peak']for r in z),rms=np.median([r['wrms']for r in z]),z_raw=sum(r['dep']*sign*(r['rawz']/r['dep'])**2 for r in z if r['dep'])/max(1e-9,np.sqrt(sum((r['rawz']/r['dep'])**2 for r in z if r['dep']))))
    return v
def fromcache(tic,sign=1,kind='multi',rank=1,verbose=True):
    t=pd.read_csv(f'scan/{tic}.csv.gz')
    r=t[(t.sign==sign)&(t.kind==kind)&(t['rank']==rank)].iloc[0].to_dict()
    data=list(unpack(tic))
    for w in [1.,1.15,.8]:
        rows=extract(data,r['P'],r['T'],r['D']*w)
        if verbose and w==1 and rows:
            print(tic,r['P'],r['D']*24)
            print(pd.DataFrame(rows)['sec cycle tc series dep err z white red peak med cov wrms'.split()].round(2).to_string(index=False))
        print(tic,w,[(kind,{k:round(float(v),2) for k,v in measure(rows,kind,sign).items() if k in ['z','depth','err','drop','chi','peak']}) for kind in ['pdc','sap']],flush=True)
def candidates():
    lines=[]
    for p in Path('scan').glob('*.csv.gz'):
        b=gzip.decompress(p.read_bytes()).splitlines()
        if len(b)>1:lines.extend(b[1:])
    if not lines:return pd.DataFrame()
    d=pd.read_csv(io.BytesIO(b'\n'.join(b[:1]+lines)))
    meta=stars().rename(columns={'sectors':'visits','score':'pri'})
    d=d.merge(meta[['tic','group','n','rad','mass','tmag','ts','prv','pem','ntce','ruwe','visits','reserve','auto']],on='tic')
    opp=d[['tic','kind','sign','score']].groupby(['tic','sign','kind'],as_index=False).score.max().rename(columns={'score':'opp'})
    opp['sign']*=-1
    d=d.merge(opp,how='left',on=['tic','sign','kind'])
    d['excess']=d.score-d.opp
    d['plausible']=d.rp.between(.3,2.85)&(d.P.between(d.prv*.825,d.pem*1.22))&d.dr.between(.38,1.33)
    d['strength']=d.score-.36*(d.opp.clip(5.7,14.)-5.7)-.9*np.maximum(np.sqrt(d.chi)-1.25,0)-.55*(d.n2<3)-.42*(d.minz<-2.)
    return d.sort_values('strength',ascending=False)
def screen():
    d=candidates();print('n',d.tic.nunique(),len(d),flush=True)
    c=d[(d.group=='control')&(d['rank']==1)]
    c.to_csv(OUT/'controls.csv',index=False)
    pool=d[(d.group!='control')&d.plausible&(d.sectors>=2)&(d['rank']<=4)&(d.strength>5.2)].copy()
    pool['id']=pool.tic.astype(str)+'_'+pool.kind+'_'+pool.sign.astype(str)+'_'+pool['rank'].astype(str)
    pool.to_csv(OUT/'plausible.csv',index=False)
    s=OUT/'visits';s.mkdir(exist_ok=True)
    rows=[]
    for t,r in pool.groupby('tic',sort=False):
        data=None
        for u in r.itertuples():
            f=s/(u.id+'.json')
            if f.exists():
                out=json.loads(f.read_text())
            else:
                if not data:data=list(unpack(t))
                rr=extract(data,u.P,u.T,u.D*1.12)
                qa=extract(data,u.P,u.T,u.D*1.18,deg=2,bound=2.1,channels=('pdc',))
                out={k+'_'+key:val for k,records,name in [('p',rr,'pdc'),('s',rr,'sap'),('q',qa,'pdc')]for key,val in measure(records,name,u.sign).items()}
                save(f,json.dumps(out).encode())
            rows.append(dict(id=u.id,**out))
    if not len(rows):return
    x=pool.merge(pd.DataFrame(rows),on='id').fillna(0)
    x['rating']=np.minimum(x.p_z,x.z)*.4+.35*x.p_drop+.12*np.minimum(x.s_z,x.z)+.13*np.minimum(x.q_z,x.z)-.35*np.maximum(x.opp.clip(0,15)-6,0)-.8*np.maximum(np.sqrt(x.p_chi)-1.3,0)-.38*np.maximum(x.p_rms-1.3,0)-.50*np.maximum(-x.p_worst-1.3,0)-.7*(x.p_n<3)
    x=x.sort_values('rating',ascending=False)
    x.to_csv(OUT/'review.csv',index=False)
    fields='tic sign P rp flux dr z opp p_n p_z q_z s_z p_drop p_worst p_chi p_rms rating'.split()
    for sign in [1,-1]:
        print(x[x.sign==sign].drop_duplicates('tic')[fields].head(12 if sign>0 else 4).round(3).to_string(index=False))
if __name__=='__main__':
    if len(sys.argv)>1:
        for t in sys.argv[1:]:fromcache(int(t))
    else:screen()
