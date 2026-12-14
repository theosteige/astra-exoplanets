"""Frozen Gaia field test and empirical completeness within a single AF window.

This measures *sensitivity* to secondary images. Thresholds are empirical
score units and never Gaussian significances. Use the real correlated
residuals. Keep both signs. A negative added image is a diagnostic, not
a physical model of counting noise. No fitting to the primary's light curve.
"""
from epic211_binary import *
from epic211_windows import GID,TOP
from pathlib import Path
from scipy.stats import beta
import hashlib
HERE=OUT/'detector'
PLAN=OUT/'detector.sha256'
def verify():
    checkfield()
    for line in PLAN.read_text().splitlines():
        h,n=line.split(maxsplit=1)
        assert sha(OUT/n)==h,n
    HERE.mkdir(parents=True,exist_ok=True)
def split(d):
    # Keep all CCDs of each field-of-view transit together, even on the median day.
    return (dates(d)>np.median(np.unique(dates(d)))).astype(int)
def targetset(role,kind):
    gs=params()
    if role=='internal':
        d=read_img('train')
        d=d[internal(d['sid'])]
    else:d=read_img(role)
    return d,gs,np.load(modelpath(kind,role!='internal'))
def survey(role,kind='full'):
    d,gs,arr=targetset(role,kind)
    rho,pa=pa_grid()
    rows=[]
    for sid in np.unique(d['sid']):
        u=d[d['sid']==sid]
        data=setup(u,gs,arr,kind)
        s=primary(data)
        a=scoremap(s,rho,pa,split(s['d']))
        A,B=a.sum(axis=0)
        z=norm(A,B);e,l=norm(*a[0]),norm(*a[1])
        for sign in (1,-1):
            i=np.argmax(sign*z)
            good=(sign*e>=5.)&(sign*l>=5.)
            j=np.argmax(np.where(good,sign*z,-np.inf))
            rows.append(dict(sid=sid,sign=sign,n=len(s['d']),n_visit=len(np.unique(s['d']['tid'])),
                g=gs.loc[sid,'phot_g_mean_mag'],bp_rp=gs.loc[sid,'bp_rp'],nu=gs.loc[sid,'nu_eff_used_in_astrometry'],
                peak=sign*z[i],r=rho[i],pa=pa[i],ratio=A[i]/B[i],early=sign*e[i],late=sign*l[i],
                z_cons=sign*z[j]if good.any()else 0.,r_cons=rho[j]if good.any()else np.nan,
                pa_cons=pa[j]if good.any()else np.nan,n_above=int(sum(good&(sign*z>=30.))),
                chi=np.median(s['chi']),z_med=np.median(z),z_rms=np.std(z)))
        if role=='target':
            pd.DataFrame(dict(r=rho,pa=pa,A=A,B=B,z=z,first=e,last=l,ratio=A/B,
                  first_A=a[0,0],first_B=a[0,1],last_A=a[1,0],last_B=a[1,1])).to_csv(HERE/f'map_{kind}.csv',index=False,float_format='%.9g')
    t=pd.DataFrame(rows)
    if role=='null':assert t.sid.nunique()==258
    if role=='target':assert set(t.sid)=={int(GID)}
    t.to_csv(HERE/f'{role}_{kind}.csv',index=False,float_format='%.10g')
    for sign in (1,-1):
        x=t[t.sign==sign]
        print(role,kind,sign,'N',len(x),'consistent >= 30 / 45',int(sum(x.z_cons>=30)),int(sum(x.z_cons>=45)),
               'peak median p95 p99 max',np.round(np.percentile(x.peak,[50,95,99,100]),3),flush=True)
        if len(x)==1:print(x.T.to_string(header=False))
    return t
def inject(data,s,rho,pa,ratio,nuisance='base',rng=None):
    d,c,z,y,sky,f,h,h2=data
    # Positive case conserves total flux. Opposite sign uses exactly the same
    # perturbation negated to diagnose residuals at negative amplitude.
    r=abs(ratio)
    dx,t=project(d,z,rho,pa,260. if nuisance=='color' else 190.)
    cen=s['c']
    shift=r/(1+r)*dx if nuisance=='center' else 0.
    p=ev(h,cen)[0]
    a=ev(h,cen-shift)[0] if nuisance=='center' else p
    b=ev(h2,cen+dx-shift)[0]*t[:,None]
    add=s['f'][:,None]*((a+r*b)/(1+r)-p)
    if rng is not None:
        # Primary noise in the original image is deliberately retained.
        mu=np.clip(s['f'][:,None]*b*r/(1+r),0.,None)
        add+=rng.poisson(mu)-mu
    obs=y+np.sign(ratio)*add
    if nuisance=='center':
        # A second peak could reset onboard centring. Start at the observed
        # brighter peak, never at the known position of the secondary.
        peak=np.nanargmax(obs,axis=1)
        data=(d,np.where(abs(c-peak)>1.3,peak,c),z,y,sky,f,h,h2)
    return primary(data,window_floor=.02 if nuisance=='color' else .012,
                    mode='tilt' if nuisance=='tilt' else 'normal',in_obs=obs)
def direction(s,rho,pa):
    dx,t=project(s['d'],s['z'],rho,pa)
    p=ev(s['h'],s['c']+dx)[0]*t[:,None] # Search always uses the primary color.
    a=np.sum(s['wres']*p,axis=1)
    b=np.sum((s['R']@p[...,None])[:,:,0]*p,axis=1)
    g=split(s['d'])
    A=np.bincount(g,weights=a,minlength=2);B=np.bincount(g,weights=b,minlength=2)
    return norm(A.sum(),B.sum()),*norm(A,B),A.sum()/B.sum()
def trials(role='target',kind='full',nuisance='base',pilot=False):
    d,gs,arr=targetset(role,kind)
    ids=np.unique(d['sid'])
    # For controls use the 10 nearest in color and magnitude, irrespective of
    # their scores. Pilot runs are restricted to training stars.
    x=gs.loc[ids]
    near=(((x.nu_eff_used_in_astrometry-1.304)/.07)**2+((x.phot_g_mean_mag-14.66)/.65)**2).nsmallest(10)
    rr=np.unique(pa_grid()[0])
    angles=np.arange(2.5,360.,5.)
    sep=[30.,40.,50.,60.,75.,90.,110.,130.,160.,200.,245.,300.,360.,435.,510.,600.]
    contrast=np.arange(0.,7.51,.5)
    signs=[1,-1]
    if role!='target':
        angles=np.arange(2.5,360.,30.)
        sep=[40.,75.,130.,245.,435.,600.]
        contrast=np.array([1.,3.,4.5,6.,7.5])
    if nuisance!='base' or kind!='full':
        angles=angles[::2]
        sep=[30.,40.,60.,90.,130.,200.,300.,435.,600.]
        contrast=np.array([0.,1.,2.,3.,4.,5.,6.,7.,7.5])
        signs=[1]
    if pilot:
        assert role=='internal'
        near=near.iloc[:1]
        angles=angles[:3]
    rows=[]
    rng=np.random.default_rng(20261214)
    t=time.time()
    for sid in near.index:
        u=d[d['sid']==sid]
        data=setup(u,gs,arr,kind,cc=1.25 if nuisance=='color' else None)
        s=primary(data)
        for rho in sep:
            assert rho in rr
            for dm in contrast:
                for pa in angles:
                    j=5.*math.floor(pa/5.)
                    for sign in signs:
                        ratio=sign*10.**(-.4*dm)
                        v=inject(data,s,rho,pa,ratio,nuisance,rng if nuisance=='color'else None)
                        z,z0,z1,f=direction(v,rho,j)
                        vals=(sign*z,sign*z0,sign*z1)
                        assert np.isfinite(vals).all()
                        rows.append((sid,rho,pa,dm,sign,*vals,f))
            if role=='target' or pilot:print(kind,nuisance,len(rows),rho,round(time.time()-t,2),flush=True)
    out=pd.DataFrame(rows,columns='sid r angle delta_g sign score early late ratio'.split())
    out['hit']=(out.score>=30.)&(out.early>=5.)&(out.late>=5.)
    out['stress']=(out.score>=45.)&(out.early>=5.)&(out.late>=5.)
    tag=f'{role}_{kind}_{nuisance}'
    if pilot:
        print(out.groupby(['sign','r']).hit.mean().to_string())
        return
    out.to_csv(HERE/f'inject_{tag}.csv.gz',index=False,float_format='%.8g',compression={'method':'gzip','mtime':0})
    table=out.groupby(['r','delta_g','sign']).agg(n=('score','size'),fraction=('hit','mean'),strict=('stress','mean'),q05=('score',lambda v:v.quantile(.05)),median=('score','median'),min=('score','min')).reset_index()
    table.to_csv(HERE/f'recovery_{tag}.csv',index=False,float_format='%.8g')
    print('Time',time.time()-t,'Recovery',tag,flush=True)
def main():
    what,role=sys.argv[1:3]
    if what=='pilot':
        assert role=='internal'
        trials(role,pilot=True);return
    verify()
    if what=='survey':survey(role,sys.argv[3])
    elif what=='trials':trials(role,sys.argv[3],sys.argv[4])
    else:raise ValueError(what)
if __name__=='__main__':main()
