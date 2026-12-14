"""Multiplicity, control, sensitivity and calendar diagnostics for the JR discovery experiment."""
from jr_models import *
NREP=8191
def randomnull(x,p,rep=NREP):
    out=[];g=np.random.default_rng(427400311)
    models=[(a,paired_basis(a,p))for a in (make(x,k)for k in PRIMARY)]
    for mode in ['gaussian','night','week','month']:
        ans=[]
        step={'night':1.,'week':7.,'month':28.}.get(mode,1.)
        for start in range(0,rep,120):
            n=min(rep-start,120)
            if mode=='gaussian':
                u=g.normal(size=(len(x.t),n));pred=[a.M@u for a,_ in models]
            else:
                bins=x.night if mode=='night'else np.floor((x.t-REFJD)/step)
                _,inv=np.unique(bins,return_inverse=True);s=g.choice([-1.,1.],size=(max(inv)+1,n))[inv]
                pred=[a.M@(s*(a.r/np.sqrt(np.maximum(.02,np.diag(a.M))))[:,None])for a,_ in models]
            peak=np.vstack([np.max(power(a,lr,m),axis=0)for (a,lr),m in zip(models,pred)]);ans.extend(np.max(peak,axis=0))
        out.extend(dict(kind=mode,index=i,maximum=q)for i,q in enumerate(ans))
    return out
def pvalues(null,Q):
    values={}
    for mode in ['gaussian','night','week','month']:
        a=np.array([z['maximum']for z in null if z['kind']==mode]);values['p_'+mode]=(1+(a>=Q).sum())/(len(a)+1)
    return values
def aliases(x,pk):
    f=1/pk['P'];L=np.ptp(x.t);out=[]
    for name,period,factors in [('planet-b',1.6339,[1,2,.5]),('planet-c',69.57,[1,2,3,.5]),('alias-b',2.56,[1]),('alias-c',58.8,[1]),('rotation',4.57,[1,2,3,.5]),('rotation-wide',4.60,[1,2,3,.5]),('TCE42',19.1544,[1,2,.5]),('TCE46',385.727,[1,2,.5]),('year',365.2568983,list(range(1,41)))]:
        for harmonic in factors:
            original=harmonic/period
            for tag,offset in [('direct',0.),('year+',1/365.2568983),('year-',-1/365.2568983),('solar',-1.),('sidereal',-1.0027379)]:
                if name=='year'and tag!='direct':continue
                trial=abs(original+offset)
                if trial<.001:continue
                distance=abs(trial-f)*L
                if distance>1.25:continue
                window=max(abs(np.mean(np.exp(2j*np.pi*(f-q)*x.t)))for q in [original,-original])
                near=(distance<=.65 or(name=='planet-c'and distance<=.65+3*harmonic*.32/period**2*L))
                direct=(tag=='direct'and name!='year')
                veto=near and (direct or (tag!='direct'and window>.35))
                out.append(dict(source=name,order=harmonic,kind=tag,base=period,trial=1/trial,distance=distance,window=window,near=int(near),veto=int(veto)))
    return out
def controls_gate(v):
    u=[q for q in v if q['track']=='wapiti'];g=next(x for x in read('joint1151/D_results/controls.csv')if x['reduction']=='primary'and x['mode']=='control'and x['elliptic']=='1')
    assert num(g['z'])>3. and num(g['reversed'])<-3.
    assert len(u)==2
    return all(r['opposite_z']>=2.5 and .35<r['opposite']/r['reference']<1.9 for r in u)
def sensor(x,pk):
    out=[]
    for name in ['v1','v2','v3','berv','temp','bl']:
        y=getattr(x,name);m=np.isfinite(y)
        if m.sum()<20:continue
        s=slice_frame(x,m);s.y=scale(y[m]);s.err=np.ones(len(s.t))
        q=make(s,'plain')
        for mode in ['base','rotation_removed']:
            a=q
            if mode=='rotation_removed':
                A=np.column_stack((q.A,q.W@trig(q.t,4.57),q.W@trig(q.t,2.285)))
                z=(np.eye(len(q.t))-A@np.linalg.pinv(A))@q.W
                a=SimpleNamespace(**dict(vars(q),P=z,r=z@s.y,dof=len(q.t)-A.shape[1]))
            z=estimate(a,pk['P']);out.append(dict(proxy=name,mode=mode,n=int(m.sum()),**z,**transfer(a,pk)))
    return out
def apero(x,old):
    original=old['GJ4274'];lookup={n:j for j,n in enumerate(original.night)}
    j=np.array([lookup[q]for q in x.night])
    y=SimpleNamespace(t=original.t[j],y=original.y[j],err=original.err[j],night=x.night,berv=original.act[j,0],water=original.act[j,1],season=x.season)
    if max(abs(y.t-x.t))>.03:raise ValueError('old mapping')
    by=defaultdict(list)
    for name,s in old.items():
        if name=='GJ4274':continue
        M=np.column_stack([np.ones(len(s.t)),scale(s.t),scale(s.act[:,0]),scale(s.act[:,1])])
        if name=='Gl699':
            for r in read('spirou/public/models.csv.gz'):
                if r['hostname']=="Barnard's star"and r['default_flag']=='1':M=np.column_stack([M,trig(s.t,num(r['pl_orbper']))])
        e=np.hypot(s.err,4.);res=s.y-M@np.linalg.lstsq(M/e[:,None],s.y/e,rcond=None)[0]
        for n,z,h in zip(s.night,res,e):by[n].append((np.clip(z,-24.,24.),1/h**2))
    v=np.array([sum(z*w for z,w in by[n])/(1/3.**2+sum(w for z,w in by[n]))for n in x.night])
    nc=np.array([len(by[n])for n in x.night]);fit=make(y,'apero');q=make(x,'wapiti')
    a,b=fit.r,q.r;ok=nc>0
    corr=[dict(n=len(nc),other_n=int(sum(ok)),apero_r=np.corrcoef(x.y,y.y)[0,1],apero_partial=np.corrcoef(a,b)[0,1],other_partial=np.corrcoef(v[ok],b[ok])[0,1],common_rms=np.std(v[ok]))]
    proxy=SimpleNamespace(**dict(vars(x),y=x.y-v)); return y,proxy,corr
def stability(x,pk,ext):
    series=[(k,make(x,k))for k in (*PRIMARY,*AUX)]
    if ext:
        y,proxy=ext;series.extend([('apero',make(y,'apero')),('subtract_common',make(proxy,'wapiti'))])
    out=[dict(mode=k,n=a.n,**estimate(a,pk['P']),**transfer(a,pk))for k,a in series]
    part=[]
    for label,m in [('early',x.t<np.median(x.t)),('late',x.t>=np.median(x.t)),('odd',np.arange(len(x.t))%2==1),('even',np.arange(len(x.t))%2==0),('overlap',x.other==1),('isolated',x.other==0)]+[('season'+str(u),x.season==u)for u in np.unique(x.season)]:
        if m.sum()<16:continue
        a=make(slice_frame(x,m),'wapiti');part.append(dict(part=label,n=a.n,**transfer(a,pk)))
    deleted=[]
    for k in range(len(x.t)):
        m=(np.arange(len(x.t))!=k);a=make(slice_frame(x,m),'wapiti')
        deleted.append(dict(night=x.night[k],**transfer(a,pk)))
    return out,part,deleted
def possible(pk,x):
    t=np.array([num(z['rv_bjd'])for z in read(J/'schedule.csv')if z['role']=='R'and z['rv_index']])
    a=design(t,True);wave=trig(t,pk['P'])@np.array([pk['cos'],pk['sin']]);q=wave-a@np.linalg.lstsq(a,wave,rcond=None)[0]
    return np.linalg.norm(q)/5.2
def companions(x,pk):
    a=make(x,'wapiti');p=pk['P'];f=1/p;ans=[]
    for kind,z in [('daily',1.),('sidereal',1.0027379),('yr',1/365.2568983),('half_year',2/365.2568983),('half',f),('double',.5*f),('lunar',1/29.53059)]:
        for tag,d in [('plus',1),('minus',-1)]:
            if abs(f+d*z)<.0003:continue
            alt=1/abs(f+d*z);q=estimate(a,alt)
            Z=a.P@trig(x.t,p);U=a.P@trig(x.t,alt)
            window=np.linalg.norm(np.linalg.qr(Z)[0].T@np.linalg.qr(U)[0],ord=2)
            ans.append(dict(kind=kind,side=tag,period=alt,q=q['Q'],targetQ=pk['Q'],amp=q['amp'],maxcorr=window))
    return ans
def mc_geometry(x,p):
    rng=np.random.default_rng(43182);out=[];a=make(x,'wapiti');lr=paired_basis(a,p)
    draws=96;raw_t=x.t[:,None]-REFJD;true=1/rng.uniform(1/p[0],1/p[-1],draws);phi=rng.uniform(0.,2*np.pi,draws)
    for kind in ('white','resampled'):
        back=a.M@rng.normal(size=(len(a.t),draws))if kind=='white'else a.M@(a.r[:,None]*rng.choice([-1.,1.],size=(len(x.t),draws)))
        wave=np.cos(2*np.pi*raw_t/true+phi)
        for mass in (3,8,10):
            u=a.P@(wave*K(mass,true,STELLAR))
            for sign in [1,-1]:
                q=power(a,lr,back+sign*u);i=np.argmax(q,axis=0);v=np.max(q,axis=0);ok=abs(1/p[i]-1/true)*np.ptp(x.t)<.75
                out.append(dict(kind=kind,mass=mass,sign=sign,trials=draws,correct=int(ok.sum()),above4=int((ok&(v>=4.)).sum()),above5=int((ok&(v>=5.)).sum()),median=np.median(v)))
    return out
