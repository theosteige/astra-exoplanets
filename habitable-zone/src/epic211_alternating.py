"""Event-specific K2 likelihoods for unequal stars around the reported ephemeris.

Use the installed TRICERATOPS distributions, stellar relation and PyTransit
engine. Only the 'native' checks reproduce that package. The full binary
hypotheses are external diagnostics, never new package runs. No new epochs.
"""
from pathlib import Path
from types import SimpleNamespace
from contextlib import redirect_stdout
from functools import lru_cache
import sys,time,io,json,hashlib
import numpy as np,pandas as pd
from scipy.special import betaincinv,logsumexp
from scipy.stats import qmc
import epic211_marginals as m,epic211_horne as h
from epic211_eclipse import deltat
from triceratops import likelihoods as L, marginal_likelihoods as ml
D=m.OUT/'alternating'
DIGEST='7c084c55f3981776b9383ff022bbd6a0c5befea7'
M=.323295
R=.34056
NAMES={'main':'primary,noise,mild,flat,sff,pdc,quad,omit38'.split(','),
       'pixels':'horne,horne-flat,horne-125,horne-150,horne-no0,horne-no01,horne-no38,sap8,pos'.split(',')}
class Bank:
    def __init__(self,group):
        series=[];index=set();self.names=NAMES[group]
        for name in self.names:
            with redirect_stdout(io.StringIO()):
                if group=='pixels':
                    star,arg=h.setup(name)
                    base,_,extra=name.partition('-')
                    k={'horne':'primary_horne','sap8':'companion_sap','pos':'ablation_pos_nopld'}[base]
                    z=pd.read_csv(h.EXP/f'triceratops_{k}_folded.csv')
                    z=z[~z.cycle.isin({'no0':[0],'no01':[0,1],'no38':[38]}.get(extra,[]))]
                    c=z.cycle.to_numpy()
                    np.testing.assert_allclose(arg['time'],z.time_d,atol=2e-12,rtol=0.)
                else:
                    star,arg=m.setup_variant(name);v=m.SETTINGS[name]
                    lc=m.prepare_folded_transit_lc(Path.cwd(),kind=v.get('kind','FCOR'),campaigns=(5,16,18),
                        poly_deg=v.get('degree',1),half_window_d=.20,oot_inner_d=.055,clip_pos_sigma=3.5,label=name)
                    keep=(lc.cycle_ids!=v.get('omit',-1))
                    c=lc.cycle_ids[keep]
                    np.testing.assert_allclose(arg['time'],lc.time_from_mid_d[keep],atol=2e-12,rtol=0.)
            assert abs(star.stars.mass.iloc[0]-M)<1.e-10 and abs(star.stars.rad.iloc[0]-R)<1.e-10
            items=[(round(t,12),int(j))for t,j in zip(arg['time'],c)]
            assert len(set(items))==len(arg['time'])and sorted(set(c))==[i for i in [0,1,2,36,37,38,42,43]if i in c]
            index.update(items)
            series.append((items,arg))
        self.group=group
        self.t=np.array([x[0]for x in sorted(index)])
        self.j=np.array([x[1]for x in sorted(index)],int)
        self.index={a:i for i,a in enumerate(sorted(index))}
        self.width=series[0][1]['exptime'];self.per=series[0][1]['P_orb']
        self.flux=np.zeros((len(index),len(series)))
        self.w=self.flux.copy();self.const=np.zeros(len(series));self.flat=[]
        for col,(items,arg)in enumerate(series):
            assert self.width==arg['exptime']and self.per==arg['P_orb']and arg['nsamples']==20
            f=1-arg['flux_0'];s=arg['flux_err_0']
            rows=[self.index[x]for x in items]
            self.w[rows,col]=s**-2;self.flux[rows,col]=f/s**2
            self.const[col]=-.5*np.dot(f,f)/s**2-np.log(s*np.sqrt(2*np.pi))
            self.flat.append(arg['flatpriors'])
        self.flat=np.asarray(self.flat)
        assert set(self.j)=={0,1,2,36,37,38,42,43}
    def logL(self,y):
        return self.const+y@self.flux-.5*(y*y)@self.w
    def stellar(self,ms,rs,teff):
        lg=np.log10(L.G*ms*L.Msun/(rs*L.Rsun)**2)
        mask=True
        for a,k in [(ml.ldc_K_Zs,0.),(ml.ldc_K_Teffs,teff),(ml.ldc_K_loggs,lg)]:
            mask=mask&(a==a[np.argmin(abs(a-k))])
        self.u=(ml.ldc_K_u1s[mask].item(),ml.ldc_K_u2s[mask].item())
        self.ms=ms;self.rs=rs
        return self
    def setup(self,nt=20):
        L.tm.set_data(self.t,exptimes=self.width,nsamples=nt)
    def model(self,p,k,tc,ar,ci,e,w,subset=None):
        # PyTransit expects orbital longitude at periastron in radians.
        j=slice(None)if subset is None else subset
        mat=np.column_stack((k,tc,np.full(len(k),p),ar,np.arccos(ci),e,w))[j]
        if len(mat)==0:return np.zeros((0,len(self.t)))
        ldc=np.tile(self.u,(len(mat),1))
        sim=L.tm.evaluate_pv(pvp=np.ascontiguousarray(mat),ldc=ldc)
        return 1.-sim.reshape(len(mat),len(self.t))
def semi(mass,rs,p):
    return (L.G*mass*L.Msun*(p*86400./(2*np.pi))**2)**(1/3)/(L.Rsun*rs)
@lru_cache(None)
def qmin(mass):
    lo,hi=0.,1.
    for _ in range(52):
        mid=(lo+hi)/2.
        if ml.sample_q(np.array([mid]),mass)[0]>.95:hi=mid
        else:lo=mid
    return (lo+hi)/2.
def mixture(x,portion,bound):
    # Probability portion uniform on [0,bound], the rest on [0,1].
    # The returned reciprocal density integrates back to a unit uniform prior.
    cut=(1.-portion)*bound+portion
    return (np.where(x<=cut,x*bound/cut,(x-portion)/(1.-portion)),
            np.where(x<=cut,bound/cut,1./(1.-portion)))
def build(b,u,mode):
    # u columns: CDF of radius or q, eccentricity CDF, orientation, inclination.
    n=len(u);zero=np.zeros(n)
    if mode.startswith('tp'):
        flat=mode=='tpflat'
        xr,jr=mixture(u[:,0],.8,.09)if flat else (u[:,0].copy(),zero+1.)
        rp=ml.sample_rp(xr,np.full(n,M),flat)
        k=rp*L.Rearth/(R*L.Rsun);a=zero+semi(M,R,b.per)
        e=betaincinv(.867,3.03,u[:,1]);w=np.pi*2*u[:,2]
        # Same e*cos(theta) prior as the package's 90-argp model.
        jac=(1.+k)*(1.+e*np.cos(w))/(a*(1.-e*e))
        ci=jac*u[:,3]
        keep=(1.+k<=a*(1.-e))&(ci<1)
        return dict(p=b.per,k=k[keep],e=e[keep],w=w[keep],a=a[keep],ci=ci[keep],z=zero[keep],wt=(jr*jac)[keep],idx=np.where(keep)[0],r=rp[keep])
    twin=not mode.startswith('single')
    p=(2 if twin else 1)*b.per
    x0=qmin(b.ms)
    xlo,xhi=(x0,1.)if twin else ((0.,1.)if mode=='singleall'else (0.,x0))
    q=ml.sample_q(xlo+u[:,0]*(xhi-xlo),b.ms);ms=q*b.ms
    k=ml.stellar_relations(ms,zero+b.rs,zero+3500.)[0]/b.rs
    f=ml.flux_relation(ms)/(ml.flux_relation(ms)+ml.flux_relation(np.array([b.ms]))[0])
    a=semi(ms+b.ms,b.rs,p)
    if 'circular'in mode:e,ew=zero,zero+1.
    elif mode.startswith('timed'):
        xe,ew=mixture(u[:,1],.60,.005**.60)
        e=xe**(1/.60)
    else:e,ew=u[:,1]**(1/.60),zero+1.
    w=u[:,2]*2*np.pi
    v,jac=mixture(u[:,3],.90,.058)
    # Uniform cos(i) transformed to penetration / sum of radii at conjunction.
    h=(1.+k)/a
    real=h*(1.+e*np.sin(w))/(1.-e*e)
    prior=h*(1.+e*np.cos(w))/(1.-e*e)
    base=prior if mode=='native'else real
    ci=base*(1.-v)
    weight=(xhi-xlo)*ew*jac*base
    keep=(a*(1-e)>=(2. if twin else 1.+k))&(ci<1.)
    if mode=='native':
        ci=np.where(u[:,3]<.1,10.*u[:,3]*prior,real*(1.-.058*(u[:,3]-.1)/.9))
        inverse=.1/prior+.90/(.058*real)*((ci>=real*(1.-.058))&(ci<=real))
        weight=(xhi-xlo)*ew/inverse
        keep&=(ci<=prior)
    return dict(p=p,e=e[keep],idx=np.where(keep)[0],a=a[keep],ci=ci[keep],k=k[keep],w=w[keep],z=zero[keep],
        wt=weight[keep],f=f[keep],q=q[keep],v=v[keep],b1=(ci*a*(1.-e*e)/(1.+e*np.sin(w)))[keep],
        b2=(ci*a*(1.-e*e)/(1.-e*np.sin(w)))[keep])
def synth(b,s,mode):
    p,k,z,a,ci,e,w=(s[n]for n in ('p','k','z','a','ci','e','w'))
    if mode.startswith('tp'):
        yield mode,b.logL(b.model(p,k,z,a,ci,e,w))
        return
    f=s['f'][:,None]
    if mode=='native':
        # Scalar lnZ_TEB perturbs exactly equal radii, unlike its parallel path.
        y=b.model(p,k*np.where(abs(k-1)<1e-6,.999,1.),z,a,ci,e,w)*(1-f)
        yield 'native',b.logL(y)
        return
    if mode.startswith('single')or mode=='physical':
        y=b.model(p,k,z,a,ci,e,w)*(1-f)
        yield mode,b.logL(y)
        return
    delta=deltat(p,e,np.degrees(w))
    s['dtmin']=delta*1440.
    odd=(b.j%2).astype(bool)
    for name,frac in (('mid',.5),('anchor',0.)):
        if 'circular'in mode and name!='mid':continue
        if name=='mid'and 'circular' in mode:delta=z
        tc1,tc2=-frac*delta,(1.-frac)*delta
        curves=[]
        for sec,tc in [(False,tc1),(True,tc2)]:
            # For shifts above a day, neither primary nor secondary of this
            # detached 53 d system can fall in the recorded ±0.25 d samples.
            use=np.abs(tc)<1.
            y=np.zeros((len(k),len(b.t)))
            if sec:y[use]=b.model(p,1./k,tc,a/k,ci,e,w+np.pi,use)*f[use]
            else:y[use]=b.model(p,k,tc,a,ci,e,w,use)*(1.-f[use])
            curves.append(y)
        ya,yb=curves
        even_A=b.logL(np.where(odd,yb,ya));even_B=b.logL(np.where(odd,ya,yb))
        yield mode+'_'+name,np.logaddexp(even_A,even_B)-np.log(2.)
def simulate(b,mode,seed,power,chunk=2048,save=False):
    b.stellar(*((.227,.249,3300.)if 'small'in mode else (M,R,3500.)))
    draws=qmc.Sobol(4,scramble=True,seed=seed).random_base2(power)
    b.setup();summ={};top=[];nans={};timing={}
    for i in range(0,len(draws),chunk):
        s=build(b,draws[i:i+chunk],mode)
        wt=np.log(s['wt'])[:,None]
        for key,l in synth(b,s,mode):
            bad=~np.isfinite(l)
            nans[key]=nans.get(key,0)+int(np.sum(np.any(bad,axis=1)))
            l[bad]=-np.inf
            x=l+wt
            if key not in summ:summ[key]=[]
            summ[key].append(np.stack([logsumexp(x,axis=0),logsumexp(x*2,axis=0),np.max(x,axis=0),np.max(l,axis=0)]))
            if save and not key.endswith('anchor'):
                jj=np.unique(np.argpartition(x,-6,axis=0)[-6:].ravel())
                tab=pd.DataFrame({nm:ar[jj]for nm,ar in s.items()if nm not in ('z','p')})
                for j,name in enumerate(b.names):tab['lw_'+name]=x[jj,j]
                tab['seed']=seed;tab['mode']=key;tab['sample']=i+tab['idx']
                top.append(tab)
    rows=[]
    for key,sums in summ.items():
        mat=np.stack(sums)
        lz=logsumexp(mat[:,0,:],axis=0);ess=np.exp(2*lz-logsumexp(mat[:,1,:],axis=0))
        largest=np.exp(mat[:,2,:].max(0)-lz)
        for j,name in enumerate(b.names):
            if mode.startswith('tp')and (mode=='tpflat')!=b.flat[j]:continue
            rows.append(dict(case=name,model=key,seed=seed,N=len(draws),lnZ=lz[j]-np.log(len(draws)),ess=ess[j],maximum=largest[j],
                lnL=mat[:,3,j].max(),invalid=nans[key],constant=b.const[j],u1=b.u[0],u2=b.u[1],mass=b.ms,radius=b.rs))
    if top:
        f=pd.concat(top,ignore_index=True)
        a=np.unique(np.hstack([f.nlargest(15,'lw_'+name).index for name in b.names]))
        f.iloc[a].to_csv(D/f'leaders_{b.group}_{mode}_{seed}.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    return rows
def compare(b):
    b.stellar(M,R,3500.)
    # Kinematics and scalar-vs-vector numerical test on native fixture draws.
    x=pd.read_csv(m.OUT/'twins/primary_draws.csv.gz').iloc[:40]
    p=2*b.per;fr=x.fluxratios.to_numpy()
    e=x.eccs.to_numpy();we=x.argps.to_numpy()
    ar=x.a_twin.to_numpy()/(L.Rsun*R)
    inc=x.incs.to_numpy()
    k=x.radii.to_numpy()/R
    k[np.abs(k-1.)<1e-6]*=.999
    b.setup()
    y=b.model(p,k,np.zeros(len(k)),ar,np.cos(np.radians(inc)),e,np.radians(90-we))*(1.-fr[:,None])
    diff=b.logL(y)[:,0]-x.lnL_twin.to_numpy()
    print('max abs diff, native replay',abs(diff).max(), 'ld',b.u,flush=True)
    if b.group=='main':
        assert np.max(abs(diff))<1e-5,diff[:4]
def main(group,models,power,n,start=5728,save=0):
    b=Bank(group)
    if group=='main':compare(b)
    print(group,len(b.t),set(b.j),b.width,b.per)
    D.mkdir(exist_ok=True,parents=True)
    for mode in models.split(','):
        path=D/f'{group}_{mode}_{power}_{start}.csv'
        frame=pd.read_csv(path).to_dict('records')if path.exists()else []
        for seed in range(start,start+n):
            if any(x['seed']==seed for x in frame):continue
            t=time.time()
            rows=simulate(b,mode,seed,power,save=save)
            frame.extend(rows)
            tmp=path.with_suffix('.tmp');pd.DataFrame(frame).to_csv(tmp,index=False,float_format='%.15g');tmp.replace(path)
            d=rows[0]
            print(mode,d['case'],seed,'s',round(time.time()-t,2),'lnZ',round(d['lnZ'],4),'ess',round(d['ess'],1),'bad',d['invalid'],flush=True)
if __name__=='__main__':
    main(sys.argv[1],sys.argv[2],*map(int,sys.argv[3:]))

