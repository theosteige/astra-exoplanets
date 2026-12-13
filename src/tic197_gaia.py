"""Independent coverage, line-of-sight velocities and ground checks for WT 813.
Gaussian estimates in km/s. An unresolved double-lined spectrum need not measure
the true velocity of either component, in particular for nearly equal binaries.
"""
from tic197_catalog import DEST
from tic197_fit import *
from scipy.stats import chi2
from scipy.special import ndtr,ndtri
from astropy.constants import G as Grav,M_sun,M_jup
C=2.*np.pi*Grav.value/86400.*M_sun.value
def q(k):return json.loads((DATA/'sky'/(k+'.json')).read_text())
def grv(star):
    d=q(star+'0_gaia')
    assert d['source_id']==dict(A=AID,B=BID)[star] or str(d['source_id'])==dict(A=AID,B=BID)[star]
    r=pd.DataFrame(d['rv_epochs']['columns'])
    r=r[r.valid&np.isfinite(r.bjd_tdb+r.rv+r.rv_error)].sort_values('bjd_tdb')
    return r.reset_index(drop=True)
def ep(star):
    d=q(star+'0_epoch');assert d['time_scale']=='tdb'
    return pd.DataFrame(d['columns'])
def asa(star):
    d=q(star+'0_lc');a=pd.DataFrame(d['columns'])
    r=a[(a.quality==0)&a.detected.astype('bool')&(a.flux>0.)&(a.flux_err>0.)].copy()
    r=r.sort_values('bjd').reset_index(drop=True)
    return r
def tt():
    m=pd.read_csv(JOINT/'main_summary.csv').set_index('param').med
    return float(m.period),float(m.epoch),float(m.dur)
def phases():
    p,t0,d=tt();rows=[]
    for star in 'AB':
        g=ep(star)
        for band in ['g','bp','rp','rv','asas']:
            if band=='rv':
                df=grv(star);t=df.bjd_tdb.to_numpy()-2457000.
            elif band=='asas':
                df=asa(star);t=df.bjd.to_numpy()-2457000.
            else:
                t=g[(g['q_'+band]==0)]['bjd_tdb_'+band].dropna().to_numpy()-2457000.
            for per,phase in [(p,0.),(p,.5),(p*2.,0.),(p*2.,.5)]:
                x=delta(t,per,t0+phase*per)*24.
                j=abs(x)<.5*d
                rows.append(dict(star=star,band=band,n=len(t),p=per,phase=phase,count=j.sum(),cycles=len(np.unique(np.round((t[j]-t0)/per))),
                                 closest=x[np.argmin(abs(x))],t_closest=t[np.argmin(abs(x))],min_btjd=min(t),max_btjd=max(t)))
    v=pd.DataFrame(rows);v.to_csv(DEST/'other_observations.csv',index=False)
    print(v[(v.phase==0.)&(v.p==p)].round(3).to_string(index=False))
def asastest():
    p,t0,d=tt()
    rows=[]
    for star in 'AB':
        a=asa(star)
        for lab in ['full','g','V']:
            f=a if lab=='full'else a[a.band==lab]
            x=f.bjd.to_numpy()-2457000.
            mags=f.mag.to_numpy()
            groups=f.groupby(['camera','field','band'])
            y=1000.*(mags-groups.mag.transform('median').values)
            w=(1000.*f.mag_err.values)**-2.
            for shift in [0.,.5]:
                dx=delta(x,p,t0+shift*p)
                g=template(dx,d/24.,.001)
                # Template may be defined periodically, at exact test time.
                g[abs(dx)>.12]=0.
                h=abs(g)>.02
                if sum(h)==0:continue
                # Sensitivity to deviations by night, retaining all transit and
                # control nights. Do not pool the A/B apertures.
                X=pd.get_dummies(f.camera.astype(str)+'_'+f.field.astype(str)).values.astype(float)
                wg=np.sqrt(w)
                def proj(B):return B-X@np.linalg.lstsq(X*wg[:,None],B*wg,rcond=None)[0]
                g1=proj(g)
                den=(w*g1*g1).sum()
                val=(w*y*g1).sum()/den
                influence=(proj(y-val*g)*w*g1)/den
                blocks=np.unique(np.floor(x+.8),return_inverse=True)[1]
                cl=np.sqrt((np.bincount(blocks,weights=influence)**2).sum())
                alt=(1000*(f.mag.to_numpy()-groups.mag.transform('median').to_numpy()))
                row=dict(star=star,band=lab,shift=shift,n=len(x),inside=h.sum(),nights=len(np.unique(blocks[h])),mag_milli=val,
                   err_milli=1./np.sqrt(den),cluster_milli=cl,robust_all_milli=robust(alt))
                rows.append(row)
                if lab=='full' and not shift:
                    f.loc[h].assign(btjd=x[h],offset_min=1440*dx[h],mmag=alt[h],profile=g[h]).to_csv(DEST/f'ground_{star}.csv',index=False)
    d=pd.DataFrame(rows);d.to_csv(DEST/'ground_profile.csv',index=False)
    print(d[d.band=='full'].round(3).to_string(index=False))
def rvdata(star,mode='all'):
    a=grv(star)
    if mode=='clean':a=a[a.outlier_status==0]
    t=a.bjd_tdb.to_numpy()-2457000.;y=a.rv.to_numpy();e=a.rv_error.to_numpy()
    if mode=='individual':e=np.ones_like(y)*e.mean()
    return t,y,e
def amplitude(p,m,r,e=0.,sini=1.):
    return np.cbrt(C/p)*r/(m+r)**(2./3.)*sini/np.sqrt(1.-e*e)*.001
def circ():
    p,t0,d=tt()
    rows=[]
    for star in 'AB':
        for mode in ['all','clean','individual']:
            t,y,r=rvdata(star,mode)
            for mult in [1,2]:
                for baseline in ['const','slope','1519']:
                    Z=np.ones((len(t),1))
                    if baseline=='slope':Z=np.c_[Z,(t-t.mean())/1000.]
                    if baseline=='1519':Z=np.c_[Z,np.sin(2.*pi*t/1519.),np.cos(2.*pi*t/1519.)]
                    phase=2.*pi*(t-t0)/(mult*p)
                    def solve(X):
                        a=X/r[:,None];b=y/r;coef=np.linalg.lstsq(a,b,rcond=None)[0]
                        err=np.sqrt(np.diag(np.linalg.inv(a.T@a)))
                        chi=((a@coef-b)**2).sum()
                        return coef,err,chi
                    coef,err,chi0=solve(Z)
                    w,u,q=solve(np.c_[Z,-np.sin(phase)])
                    w2,u2,q2=solve(np.c_[Z,-np.sin(phase),np.cos(phase)])
                    qmax=w[-1]+u[-1]*ndtri(1.-.05*ndtr(w[-1]/u[-1]))
                    K08=amplitude(mult*p,.588 if star=='A'else .485,.08)
                    rows.append(dict(star=star,mode=mode,mult=mult,baseline=baseline,n=len(t),med_err=np.median(r),null=chi0,dof=len(t)-len(coef),pnull=chi2.sf(chi0,len(t)-len(coef)),
                          K=w[-1],Ke=u[-1],qmax=qmax,K08=K08,chi=q,p=chi2.sf(chi0-q,1),p2=chi2.sf(chi0-q2,2),K2=w2[-2],Kcos=w2[-1]))
    v=pd.DataFrame(rows);v.to_csv(DEST/'circular_velocity.csv',index=False)
    print(v[(v['mode']=='all')&(v.baseline=='const')].round(4).to_string(index=False))
def kepler(t,p,t0,e,om):
    # Velocity phase consistent with transit u = pi/2 (edge-on).
    E0=np.arctan2(np.sqrt(1.-e*e)*np.cos(om),e+np.sin(om))
    mean=E0-e*np.sin(E0)+2.*pi*(t[None,:]-t0)/p
    wr=(mean+pi)%(2.*pi)-pi
    ex=wr+np.sign(wr)*.75*e
    for j in range(13):
        ex-=(ex-e*np.sin(ex)-wr)/(1.-e*np.cos(ex))
    assert np.max(abs(ex-e*np.sin(ex)-wr))<1e-8
    return ((np.cos(ex)-e)*np.cos(om)-np.sqrt(1.-e*e)*np.sin(ex)*np.sin(om))/(1.-e*np.cos(ex))+e*np.cos(om)
def gridtest(star,mult,mode='all',n=65536,seed=41817):
    p,t0,d=tt();p*=mult
    t,y,r=rvdata(star,mode)
    rng=np.random.default_rng(seed)
    vals=rng.random((n,5))
    e=(.94*vals[:,0])[:,None];om=(2.*pi*vals[:,1])[:,None]
    ms,rs=((.58804,.60015)if star=='A'else(.48545,.48743))
    keys=[]
    # eccentricity, omega, duration consistency and projected velocities
    v=kepler(t,p,t0,e,om)
    # Integrate a uniform offset. Include additional jitter with half-normal
    # width 1 km/s as a stress test of the nominal Gaia errors.
    for mass in [M_jup.value/M_sun.value*13.,.03,.075,.08,.12,.2]:
        a=AR*np.cbrt((ms+mass)*p*p)/rs
        k=max(.09,mass)/rs
        b=vals[:,2]*(1.+k)
        g=1.+e[:,0]*np.sin(om[:,0])
        ci=b/a*g/(1.-e[:,0]**2)
        sini=np.sqrt(1.-ci*ci)
        length=24.*p/np.pi*np.arcsin(np.sqrt((1.+k)**2-b*b)/a/sini)*np.sqrt(1.-e[:,0]**2)/g
        geom=g/(1.-e[:,0]**2)
        vel=v*amplitude(p,ms,mass,e,sini[:,None])
        good=(a*(1.-e[:,0])>(1.+k))
        for jitter in ['fixed','scale']:
            ll=[];ln=[];pr=[]
            for j in ([0.] if jitter=='fixed' else np.arange(.0,5.01,.25)):
                wt=1./(r*r+j*j);w=wt.sum()
                err=y[None,:]-vel
                c=.5*(np.log(wt).sum()-np.log(w))
                par=-.5*j**2 if j>0. else -np.log(2.)
                err-=((err@wt)/w)[:,None];y0=y-(y@wt)/w
                ll.append(-.5*(err*err)@wt+c+par)
                ln.append(-.5*(y0*y0)@wt+c+par)
            logl=logsumexp(ll,axis=0)-logsumexp(ln)
            for key,keep in [('low',(e[:,0]<.35)),('any',good),('duration',abs(length-d)<.55)]:
                i=keep&good
                prior=geom[i]/geom[i].sum()
                keys.append(dict(star=star,mult=mult,mode=mode,noise=jitter,mass_solar=mass,mass_jup=mass*M_sun.value/M_jup.value,
                       select=key,count=i.sum(),best=logl[i].max(),frac_gt1=np.mean(logl[i]>0.),frac_gt01=np.mean(logl[i]>np.log(.1)),
                       avg_logr=logsumexp(logl[i],b=prior),max_e=e[i,0][logl[i].argmax()]))
    return keys
if __name__=='__main__':
    phases();asastest();circ()
    tables=[]
    if 'quick' not in sys.argv:
        for star in 'AB':
            for m in [1,2]:
                for mode in ['all','clean']:
                    tables.extend(gridtest(star,m,mode))
                    pd.DataFrame(tables).to_csv(DEST/'velocity_grid.csv',index=False)
                    print('grid',star,m,mode,len(tables),flush=True)
