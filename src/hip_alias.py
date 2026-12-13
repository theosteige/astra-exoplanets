"""Predict additional transits at exact period divisors and measure parity and phase offsets.
We use no manually excluded data in the search for missing events.
"""
from hip_check_controls import *
from scipy.stats import chi2
from functools import lru_cache
@lru_cache(None)
def packet(sec,field):
    q=native(sec)
    t=q['TIME'];f=q[field];e=q[field+'_ERR']
    mask=(q['QUALITY']==0)&np.isfinite(t+f+e)&(f>0)&(e>0)&(~others(t))
    return t[mask],f[mask],e[mask]
def evaluate(sec,tc,ref,span=.62,field='PDCSAP_FLUX',deg=1,exclude=True):
    t,f,e=packet(sec,field)
    l,r=np.searchsorted(t,[tc-span,tc+span]); x=t[l:r]-tc;y=f[l:r];err=e[l:r]
    if len(x)<30:return None
    if exclude:
        keep=(abs(delta(x+tc,ref.period,ref.epoch))>.17)
        x=x[keep];y=y[keep];err=err[keep]
    if len(x)<35:return None
    d=ref.durh/24.
    m=abs(x)<d*.47
    o=abs(x)>.56*d
    if m.sum()<16 or o.sum()<24:return None
    base=np.median(y[o]);err=err/base*1.e6;y=(y/base-1.)*1.e6
    # Bounded outlier filter; clipping is symmetric and much wider than transit depths.
    keep=abs(y)<max(6500.,7*mad(y))
    x=x[keep];y=y[keep];err=err[keep];m=m[keep];o=o[keep]
    if len(x)<32 or m.sum()<15 or o.sum()<23:return None
    X=np.column_stack([x**i for i in range(deg+1)])
    g=-transit(x,ref.period,ref.k,ref.b,d)/(1.e6*ref.k**2)
    A=np.column_stack([X,-g])
    U=np.linalg.pinv(A/err[:,None])/err[None,:]
    coef=U@y;resid=y-A@coef
    white=np.sqrt(np.sum((U[-1]*err)**2))
    se=np.linalg.norm(U[-1])*mad(np.diff(resid))/np.sqrt(2.)
    block=[]
    for start in np.arange(0,1,.20):
        ind=np.floor((x+span)*48+start).astype(int)
        block.append(np.linalg.norm(np.bincount(ind,weights=resid*U[-1])))
    sigma=max(white,se,float(np.median(block)))
    if sigma>800.:return None
    return dict(sec=sec,tc=tc,depth=coef[-1],err=sigma,z=coef[-1]/sigma,nom=white,n=m.sum(),side1=(o&(x<0)).sum(),side2=(o&(x>0)).sum())
def combine(ev):
    if len(ev)==0:return dict(n=0)
    a=pd.DataFrame(ev)
    w=1./a.err.values**2;d=np.average(a.depth,weights=w)
    e=w.sum()**-.5
    return dict(n=len(a),nsec=a.sec.nunique(),cad=a.n.sum(),depth=d,err=e,z=d/e,chi2_0=np.sum(a.z**2),chi2_depth=np.sum(w*(a.depth.values-d)**2),maxz=a.z.max(),minz=a.z.min())
def windows(ref,step,frac,span=.62,field='PDCSAP_FLUX',deg=1,exclude=True):
    out=[]
    for s in SEC:
        t=packet(s,field)[0]
        for n in range(int(np.ceil((t.min()-.14-ref.epoch)/step-frac)),int(np.floor((t.max()+.14-ref.epoch)/step-frac))+1):
            tc=ref.epoch+(n+frac)*step
            if exclude and abs(delta(tc,ref.period,ref.epoch))<.27:continue
            v=evaluate(s,tc,ref,span,field,deg,exclude)
            if v:out.append(dict(**v,cycle=n))
    return out
def run():
    a=pd.read_csv(OUT/'first_native_fits.csv').query("label=='long' and field=='PDCSAP_FLUX'").reset_index(drop=True)
    rows=[];details=[];parities=[]
    for refid in [0,1]:
        ref=a.iloc[refid]
        full=ref.k**2*1e6
        for case,field,deg in [('pdc','PDCSAP_FLUX',1),('sap','SAP_FLUX',1),('quad','PDCSAP_FLUX',2)]:
            for j in range(2,87 if case=='pdc' and refid==0 else 13):
                p=ref.period/j;ev=windows(ref,p,0.,span=min(.62,.49*p),field=field,deg=deg)
                c=combine(ev)
                rec=dict(ref=refid,method=case,div=j,P=p,**c)
                if c['n']:
                    rec['discrepancy']=(full-c['depth'])/c['err']
                    rec['delta_chi_fixed']=((c['depth']-full)/c['err'])**2-c['z']**2
                    rec['delta_chi_joint']=(c['depth']-full)**2/(c['err']**2+(full/np.sqrt(ref.dchi))**2)
                rows.append(rec)
                if j<=12:details.extend([dict(ref=refid,method=case,div=j,**v) for v in ev])
            ev=windows(ref,ref.period,0.,field=field,deg=deg,exclude=False)
            q=[combine([v for v in ev if v['cycle']%2==i]) for i in [0,1]]
            parities.append(dict(ref=refid,method=case,even=q[0]['depth'],e_even=q[0]['err'],odd=q[1]['depth'],e_odd=q[1]['err'],z=(q[0]['depth']-q[1]['depth'])/np.hypot(q[0]['err'],q[1]['err'])))
    z=pd.DataFrame(rows);z.to_csv(OUT/'aliases.csv',index=False)
    u=z[(z.ref==0)&(z.method=='pdc')]
    print('missing:',u[u.n==0]['div'].values,'least disfavored',u.loc[u.delta_chi_joint.idxmin()]['div'])
    print(u.head(9)[['div','P','n','nsec','depth','err','z','delta_chi_fixed','delta_chi_joint']].round(2).to_string(index=False))
    pd.DataFrame(details).to_csv(OUT/'aliases_events.csv',index=False)
    q=pd.DataFrame(parities);q.to_csv(OUT/'odd_even.csv',index=False);print(q.round(2).to_string(index=False))
    phases=[]
    for refid in [0,1]:
        ref=a.iloc[refid]
        for phi in np.linspace(.0125,.9875,781):
            ev=windows(ref,ref.period,phi)
            c=combine(ev)
            phases.append(dict(ref=refid,phase=phi,**c))
    w=pd.DataFrame(phases);w.to_csv(OUT/'secondary.csv',index=False)
    for sel in [w[(w.ref==0)&(w.n>=2)],w[(w.ref==1)&(w.n>=2)]]:
        print(sel.loc[[sel.z.idxmax(),sel.z.idxmin(),(sel.phase-.5).abs().idxmin()],['ref','phase','n','depth','err','z']].round(3).to_string(index=False))
if __name__=='__main__':run()
