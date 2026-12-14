"""Exploratory D-only alias, lag, rotation and seasonal tests for GJ 4274."""
from jx_diag import *
def features(a,keys):
    return np.column_stack([scale(v)for v in keys])
def near(a,pk,tables):
    t=a.t;L=np.ptp(t)
    # Use integer combinations with bounded orders. Day plus one year equals one sidereal day.
    # Negative signs of the total frequency duplicate the same sinusoid, keep the positive only.
    checks=[];direct=[];generic=[]
    for (b,c,r,d,y) in product(range(-2,3),range(-6,7),range(-4,5),range(-2,3),range(-3,4)):
        q=abs(b)+abs(c)+abs(r)
        if q==0 or q>4 and not (b==r==0):continue
        rotlist=(4.57,4.60,4.5975)if r else (4.57,)
        for rot in rotlist:
            f=b/KNOWN[0]+c/KNOWN[1]+r/rot+d+y/Y
            if f<=0:continue
            dx=abs(f-F)*L
            tol=L*(abs(b)*.0001/KNOWN[0]**2+abs(c)*.32/KNOWN[1]**2)
            dscale=abs(f-F)/max(1e-6,np.hypot(tol,1.)/L)
            xy=b/KNOWN[0]+c/KNOWN[1]+r/rot
            base=dict(b=b,c=c,spin=r,rotp=rot,day=d,year=y,p=1/f,firstorder_tol=tol,dfT=dx,scaled=dscale,complexity=q+abs(y)+abs(d))
            generic.append(base)
            if not (dx<=1.25 or dscale<1.5):continue
            if abs(xy)<1e-7:continue
            window=max(abs(np.exp(2j*np.pi*(xx-F)*t).mean())for xx in (xy,-xy))
            raw=estimate(a,1/f);Z=a.P@trig(t,1/abs(xy));S0=a.P@trig(t,P)
            rank2=np.linalg.norm(Z)>1e-7
            corr=np.linalg.norm(np.linalg.qr(Z)[0].T@np.linalg.qr(S0)[0],2)if rank2 else np.nan
            q1=estimate(a,1/abs(xy))['Q']if rank2 else np.nan
            q2=estimate(change(a,trig(t,1/abs(xy))),P)['Q']if rank2 else np.nan
            checks.append(dict(**base,proposal_Q=raw['Q'],raw_p=1/abs(xy),window=window,rho=corr,raw_Q=q1,Q_after_raw=q2))
    for kind in ('b','c','spin','mixed','all'):
        valid=[s for s in generic if (kind=='all'or (sum(int(s[u]!=0)for u in ['b','c','spin'])>1 if kind=='mixed'else s[kind]and sum(int(s[u]!=0)for u in ['b','c','spin'])==1))]
        idx=min(valid,key=lambda z:z['dfT']);n1=sum(a['dfT']<=1.25 for a in valid)
        # Print the search volume. Accidental near-matches are common in this enumeration.
        direct.append(dict(type=kind,n=len(valid),within=n1,**idx))
    tables['combinations']=sorted(checks,key=lambda z:z['dfT']);tables['comb_count']=direct
def lag(x,pk,tables):
    pairs=[];cycles=[];chunks=[]
    for mode in ('plain','wapiti','magnetic'):
        a=make(x,mode);hc=a.r/np.sqrt(np.maximum(.02,np.diag(a.M)))
        m=change(a,trig(a.t,P));post=m.r/np.sqrt(np.maximum(.02,np.diag(m.M)))
        i,j=np.triu_indices(len(hc),1);dt=abs(a.t[i]-a.t[j]);peak=trig(a.t,P)@np.array([pk['cos'],pk['sin']])/pk['amp']
        for d in list(range(1,61))+[MOON/2,MOON,1.5*MOON,P,2*P,3*P]:
            z=abs(dt-d)<=.55
            def detail(vec):
                s1,s2=vec[i[z]],vec[j[z]]
                return np.sum(s1*s2)/np.sqrt((s1@s1)*(s2@s2))if len(s1)>2 else np.nan
            pairs.append(dict(mode=mode,d=d,pairs=int(z.sum()),n_unique=len(np.unique(np.r_[i[z],j[z]])),resid_corr=detail(hc),post_corr=detail(post),template_corr=detail(peak)))
        for name,g in [('season',x.season),('15d',np.floor((x.t-REFJD)/15.)),('moon',np.floor((x.t-REFJD)/MOON)),('batch',np.r_[0,np.cumsum(np.diff(x.t)>8.)]),('third',np.arange(len(x.t))//19)]:
            for h in np.unique(g):
                b=g==h;s=slice_frame(x,~b);r=make(s,mode)
                if r.dof<=2:continue
                z=transfer(r,pk)
                # Predict held-in training groups, with all nuisance amplitudes and RV coefficients obtained elsewhere in D. This remains post-selection.
                if mode=='magnetic':ratio=np.nan;ztest=np.nan
                else:
                    A=solve_triangular(a.W,a.A,lower=True);W=np.diag(a.W)
                    def fit(extra):
                        v=np.column_stack([A,extra])if extra is not None else A
                        r=np.linalg.lstsq(v[~b]*W[~b,None],a.y[~b]*W[~b],rcond=None)[0]
                        return (a.y[b]-v[b]@r)*W[b]
                    null=fit(None);alt=fit(trig(a.t,P));ratio=(null@null-alt@alt)
                    expect=null-alt;ztest=(null@expect)/max(np.linalg.norm(expect),1e-9)
                chunks.append(dict(mode=mode,unit=name,group=int(h),removed=int(b.sum()),first=min(x.t[b]),last=max(x.t[b]),Q=estimate(r,P)['Q'],cross_dchi=ratio,cross_signed=ztest,**z))
        for kind,b in [('first2',x.season<2),('2023',x.season==2),('early23',(x.season==2)&(x.t<np.median(x.t[x.season==2]))),('late23',(x.season==2)&(x.t>=np.median(x.t[x.season==2]))),('all',np.ones(len(x.t),bool))]:
            if sum(b)<16 and mode!='plain':continue
            s=make(slice_frame(x,b),mode)
            p=1/np.linspace(1/16.5,1/13.2,6001);q=power(s,paired_basis(s,p))
            for k in peak_list(p,q,s.t,n=5):
                info=estimate(s,p[k]);cycles.append(dict(mode=mode,epoch=kind,n=int(sum(b)),best=k==np.argmax(q),period=p[k],Q=q[k],phase=info['phase'],K=info['amp'],z_original=transfer(s,pk)['z']))
    tables['pairs']=pairs;tables['blocks']=chunks;tables['cycles']=cycles
def snr(x,pk,old,tables):
    q=assemble(x,old);moon=features(None,[q[s]for s in ('moon_cos','moon_sin','moon2_cos','moon2_sin')])
    choices={'base':None,'lunar':trig(x.t,MOON/2),'moon4':moon,'sidereal':trig(x.t,1/(S-F)),'spin':trig(x.t,4.5975),'tell':features(None,[q[k]for k in ('BERV','TLPEH2O','AIRMASS','RV_DRIFT')]),'magtemp':features(None,[q[k]for k in ('bl','bl_abs','temp','temp_abs')]+[(~np.isfinite(x.bl)).astype(float)])}
    out=[]
    for mode in ('plain','wapiti'):
        a=make(x,mode);s=trig(x.t,P)@np.array([pk['cos'],pk['sin']])/pk['amp']
        g=transfer(a,pk);n=np.linalg.norm(a.P@s)
        for name,extra in choices.items():
            m=change(a,extra);q=transfer(m,pk);ratio=np.linalg.norm(m.P@s)/n
            out.append(dict(mode=mode,extra=name,base_z=g['z'],base_K=g['directed'],frac_info=ratio**2,expected_z=g['z']*ratio,**q))
    tables['collinearity']=out
def intranight(x,pk,rows,idx,tables):
    # Within-night test. The b and c terms use only the observed inter-night model at these frequencies.
    out=[]
    for pipe in ('primary','raw','minus','ccf'):
        data,bad=sp_reduce.projection([q for q in rows if q['star']=='GJ4274'],idx,pipe)
        t,v,e,g=np.array([[q[k]for q in data]for k in ('t','y','e','group')]);w=1/np.maximum(e,1.)
        z=np.column_stack([(g==k)for k in np.unique(g)])*w[:,None];M=np.eye(len(g))-z@np.linalg.pinv(z)
        m=sp_reduce.series(rows,idx,'GJ4274',pipe)[0]
        a=make(SimpleNamespace(t=m.t,y=m.y,err=m.err,berv=m.act[:,0],water=m.act[:,1]),'apero')
        for name,p in [('target',P),('sid-',1/(S-F)),('sid+',1/(S+F)),('lunar',MOON/2)]:
            A=np.column_stack([a.A,a.W@trig(a.t,p)])
            coef=np.linalg.lstsq(A,a.W@a.y,rcond=None)[0]
            y=M@(w*(v-np.column_stack([trig(t,k)for k in KNOWN])@coef[2:6]))
            tpl=M@(w*(trig(t,p)@coef[-2:]));norm=np.linalg.norm(tpl)
            sig=np.sqrt(y@y/(len(g)-z.shape[1]));dur=np.array([np.ptp(t[g==k])for k in np.unique(g)])
            out.append(dict(pipe=pipe,name=name,p=p,n=len(g),nights=z.shape[1],med_span_min=np.median(dur)*1440,raw_unit_rms=sig,pred_norm=norm/sig,match_z=y@tpl/(norm*sig),delta_chi2=(2*y@tpl-norm**2)/sig**2))
    tables['intranight']=out
def run():
    x,pk,old,r,idx=source();tables={}
    near(make(x,'plain'),pk,tables);lag(x,pk,tables);snr(x,pk,old,tables);intranight(x,pk,r,idx,tables)
    for k,v in tables.items():write_new(k,v);print(k,len(v))
if __name__=='__main__':run()
