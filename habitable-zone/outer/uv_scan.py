"""Three-star period, sign-symmetric resampling and fixed phase coherence checks."""
from uv_model import *
from co_search import wild,localpeaks
def controls(s):
    out=[]
    for q in CLOCK[s.id]:
        a=model(s,omit=q);z=peak(a,q)
        if s.id in PLAN and q==CLOCK[s.id][0]:
            h=signature(s.id,s.t);tag,P,epoch,e,w=PLAN[s.id]
            k,err,t=signed(a,h);minus=signed(a,-h)[2]
            if abs(t+minus)>1.e-9:raise ValueError('control')
            fixed=int(t>=2.)
        else:tag='';P=epoch=e=w=k=err=t=minus=np.nan;fixed=0
        out.append(dict(id=s.id,mode=s.pipe,planet=tag,P_prior=P,epoch=epoch,e=e,w=w,prior_K=k,prior_err=err,prior_z=t,reversed_z=minus,pass_fixed=fixed,**z))
    return out
def independent(a,p,phase):
    s=a.s;rows=[]
    for name,labels in [('season',np.floor((s.t-min(s.t))/YR)),('night',s.t.astype(int))]:
        for val in np.unique(labels):
            use=labels!=val
            if sum(use)<24 or len(np.unique(s.era[use]))<2:continue
            z=model(restrict(s,use));vals=sign(z,p,phase)
            rows.append(dict(id=s.id,P=p,drop=name,group=val,n_removed=sum(~use),**vals))
    return rows
def proxycheck(s,p):
    rows=[]
    for key in PROXY:
        y,m=indicator(s,key)
        if sum(m)<10:continue
        sub=restrict(s,m);x=sub.t-np.mean(sub.t);cols=np.column_stack([(sub.era==g)*1. for g in np.unique(sub.era)]+[x/YR])
        if len(cols)-cols.shape[1]<8:continue
        a=build(sub,cols,y[m]);r=point(a,p)
        rows.append(dict(id=s.id,proxy=key,n=len(y[m]),p_proxy=r['p_fixed'],z_proxy=r['raw_z'],rho=np.corrcoef(y[m],sub.y)[0,1],P=p))
    return rows
def injections(a,w):
    s=a.s;out=[];t=s.t
    candidates=np.linspace(2,len(w.p)-3,19).astype(int)
    for j in candidates:
        p=w.p[j]
        if aliases(s,p)['veto']:continue
        for phase in (0.,np.pi/2):
            h=project(a,signal(t,p)@np.array([np.cos(phase),np.sin(phase)]))
            for m in (3.,10.):
                for sign0 in (-1,1):
                    amp=sign0*K(m,p,s.star['mass'])
                    v=a.r+amp*h;d=(v@w.c)**2+(v@w.d)**2;k=int(np.argmax(d))
                    pos=(v@h)/(h@h)
                    z=pos/np.sqrt((v@v-(v@h)**2/(h@h))/((a.dof-1)*(h@h)))
                    out.append(dict(id=s.id,P=p,mass=m,phase=phase,sign=sign0,added=amp,fit=pos,z=z,peak=w.p[k],
                        recovered=int(abs(1./w.p[k]-1./p)*np.ptp(t)<.5 and z*sign0>=4.)))
    return out
def runone(D,k,tiny=False):
    a0=pack(D,k);a=model(a0);p=periods(a0)
    # Exact ties with fixed nuisance terms have zero norm.
    p=p[np.min(np.abs(1./p[:,None]-1./np.asarray(CLOCK[k]+ROT[k])[None,:]),axis=1)*np.ptp(a.t)>1.e-4]
    w=grid(a,p);sel=localpeaks(a,p,w,n=6)
    bootstrap=wild(a,w,sel,draws=31 if tiny else 8191,seed=38519+int(k[1:]))
    for m in bootstrap:
        m.pop('bonf5');m['adj3']=min(1.,3.*m['p']);m['primary']=int(m['days']==7 and m['rank']==1)
    tops=[]
    for i,q in enumerate(sel):
        d=peak(a,q);tops.append(dict(id=k,rank=i+1,n=len(a.t),ngrid=len(p),rms=np.std(a.s.y),dof=a.dof,**d,**aliases(a0,q)))
    best=tops[0];q=best['P'];phase=best['phase']
    coherence=instfit(a0,q,phase)
    deletions=independent(a,q,phase)
    proxies=proxycheck(a0,q)
    tests=[];audit=[];ctrl=[]
    for mode in ['main','drs','native','flat','relaxed','pure','quad','activity','year','harmonics']:
        if mode in ('main','drs','native','flat','relaxed'):
            s=pack(D,k,mode);fit=model(s);audit.extend(s.info);ctrl.extend(controls(s))
        else:fit=model(a0,mode)
        t=sign(fit,q,phase);z=peak(fit,q)
        tests.append(dict(id=k,variant=mode,n=len(fit.t),P=q,free_amp=z['A'],phase_change=((z['phase']-phase)/(2*np.pi)+.5)%1.-.5,**t))
    p7=next(r['adj3']for r in bootstrap if r['primary'])
    p30=next(r['adj3']for r in bootstrap if r['days']==30 and r['rank']==1)
    flags={
        'family':p7<.05 and p30<.10,
        'amplitude':best['raw_z']>=5. and best['mass']<=10.,
        'hz':max(a.s.star['inner'],a.s.star['inner_alt'])<q<min(a.s.star['outer'],a.s.star['outer_alt']),
        'distinct':not best['veto'],
        'coherence':all(r['positive_z']>=1. and abs(r['shift_cycles'])<=.20 and r['difference_p']>.01 for r in coherence),
        'stable':min(r['z']for r in tests)>1.5 and all(r['z']>0 for r in deletions),
        'proxy':not any(r['p_proxy']<.01 for r in proxies)}
    decision=dict(id=k,host=a.s.star['star'],P=q,K=best['A'],Msini=best['mass'],Z=best['raw_z'],p7_adj=p7,p30_adj=p30,
                  **{t:int(v)for t,v in flags.items()},eligible=int(all(flags.values())))
    return dict(tops=tops,bootstrap=bootstrap,instruments=coherence,deletions=deletions,activity=proxies,tests=tests,reduction=audit,
                controls=ctrl,injections=injections(a,w),decisions=[decision])
def all_results(D,tiny=False):
    out=defaultdict(list)
    for k in SCIENCE:
        try:result=runone(D,k,tiny)
        except (ValueError,np.linalg.LinAlgError)as e:
            if tiny:raise
            out['unusable'].append(dict(id=k,reason=str(e)[:80],test_proposal=0));continue
        for name,rows in result.items():out[name].extend(rows)
    eligible=any(x['mode']=='main'and x['pass_fixed']for x in out['controls'])
    for r in out['decisions']:
        r['any_control']=int(eligible);r['test_proposal']=int(r['eligible']and eligible)
    return out
def simulate():
    if REG.exists():raise FileExistsError
    # Simulated noise and template injections on the registered calendar, with no velocity columns read.
    c,r=discoverable();gen=np.random.default_rng(194434);D={k:[]for k in DROW}
    for z in c:
        k=z['id'];bank=z['bank'];t=z['bjd']
        x={p:float(gen.normal())for p in DPROJ[bank].split()}
        x.update(id=k,recno=z['recno'],BJD=t,Flag=0,SNRDRS=50,Inst=z['inst'])
        h=6.*np.sin(2*np.pi*(t-REF)/43.33)
        if k in PLAN:h+=3.*signature(k,np.array([t]))[0]
        for key in ['RVel','DRVmlcnzp','DRVmlc','RVdrsnzp']:x[key]=float(h+gen.normal());x['e_'+key]=1.
        D[bank].append(x)
    z=all_results(D,True)
    if any(abs(x['P']-43.33)>.05 for x in z['decisions']):raise ValueError('calendar injection')
    m=dict(utc=now(),design=dig(Path('uv_scan.py')),n=len(c),uv_closed=len(r),rows={k:len(a)for k,a in z.items()},calendar_injection_days=43.33,synthetic_periods=[x['P']for x in z['decisions']])
    jwrite(UV/'synthetic.json',m);print(m)
if __name__=='__main__':simulate()
