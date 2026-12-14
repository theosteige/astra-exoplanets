"""Evaluate the same 60–100 millisolarmass companion in each observing band.

Retrospective sensitivity check. No additional measurements are opened.
Photocenter constraints use the noisier control calibration and give the
companion the more favorable of two opposite nodes. Report distinct loss
floors rather than multiplying missed-detection probabilities.
"""
import numpy as np,pandas as pd,sys,hashlib,time
import epic211_motion as mo
import epic211_joint as joint
import epic211_sky_rates as rates
import epic211_sky_inject as sm
import epic211_late_colors as colors
from pathlib import Path
from functools import lru_cache
HERE=joint.V/'ultracool'
LOCAL=mo.WORKING/'late'
K=joint.TOP/'image211/outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv'
@lru_cache(None)
def projection():
    rates.check()
    tr,dat,idx=mo.prepare()
    d,g,arr=mo.targetset('target','full')
    red=mo.setup(d,g,arr,cc=1.25)
    return tr,dat,idx,red,mo.primary(dat),mo.primary(red,window_floor=.02)
@lru_cache(None)
def mapper():
    d,x,y,g=sm.get('target')
    return (sm.dates(d)-1342.53)/365.25,[sm.init(d,g,x,y,mode)for mode in ('full','simple')]
def newpop(n,seed,law):
    t=mo.population(n,seed).drop(columns=['blend_m1','blend_dg'])
    t['m2']=.060+.040*(t.m2-.1)/(mo.M1-.1)
    t['q']=t.m2/mo.M1
    t['p']=t['blend_p']=np.sqrt(t.a**3/(mo.M1+t.m2))
    for k,val in colors.physical(t.m2.to_numpy(),law).items():t[k]=val
    return t
def astrometry(t):
    tr,dat,idx,red,s,sx=projection()
    en=mo.ProjectedLikelihoodEngine(tr,tr.err_p90_mas.to_numpy())
    year=np.r_[tr.t_yr,2007.857773-mo.TREF,2016.059-mo.TREF]
    out=[]
    for i in range(0,len(t),2048):
        k=t.iloc[i:i+2048]
        E,N=mo.xy(k,year);r=np.hypot(E,N)
        dc=mo.astrom(k,en,tr,E[:,:-2],N[:,:-2],k.dg.to_numpy())[0]
        out.append(np.c_[dc,r[:,:-2].min(axis=1),r[:,:-2].max(axis=1),r[:,-2:]])
    t[['dc','rmin','rmax','rc','rk']]=np.vstack(out)
    c=joint.bound_cfht()[0]
    k=pd.read_csv(K,comment='#',header=None).set_index(0)[1].sort_index()
    assert k.index.is_unique and np.all(np.diff(k)>=0.) and k.index.min()>=1.
    t['margi']=joint.limit(t.rc.to_numpy(),c)-t.di
    t['margk']=joint.limit(t.rk.to_numpy(),k)-t.dk
def af(t,seed):
    tr,dat,idx,red,s,sx=projection()
    loc=t.index[(t.rmin>=15.)&(t.rmax<=600.)]
    print('AF tracks',len(loc),flush=True)
    t['afmax']=t['afresp']=t['afhalf']=t['afz']=t['afsplit']=-1000.
    result=[]
    for b in range(0,len(loc),256):
        a=t.loc[loc[b:b+256]]
        E,N=mo.xy(a,tr.t_yr.to_numpy())
        for i,row in enumerate(a.itertuples()):
            rho=np.hypot(E[i,idx],N[i,idx]);pa=np.degrees(np.arctan2(E[i,idx],N[i,idx]))
            pos=pa-2.5
            base=np.asarray(mo.direction(s,rho,pos)[:3])
            weak=np.asarray(mo.direction(sx,rho,pos)[:3])
            raw=max(abs(mo.direction(s,rho,pa)[0]),abs(base[0]),abs(weak[0]))
            amp=10**(-.4*row.dg)
            signed=[];response=[]
            for frame,tag,empty in [(dat,'base',base),(red,'color',weak)]:
                for sg in (1,-1):
                    # Couple the photon-noise realization across paired signs.
                    rng=None if tag=='base'else np.random.default_rng(seed+int(row.i))
                    fit=mo.inject(frame,s,rho,pa,sg*amp,tag,rng)
                    val=np.asarray(mo.direction(fit,rho,pos)[:3])
                    signed.append(sg*val);response.append(sg*(val-empty))
            z,e,l=np.min(signed,axis=0);zr,er,lr=np.min(response,axis=0)
            result.append((raw,zr,min(er,lr),z,min(e,l)))
    if len(loc):t.loc[loc,['afmax','afresp','afhalf','afz','afsplit']]=np.asarray(result)
def sky(t,seed):
    years,detectors=mapper()
    loc=t.index[(t.rmax>=345.)&(t.rmin<=1910.)]
    print('SM tracks',len(loc),flush=True)
    t['sm']=t['sm18']=t['sm12']=False
    for j in range(0,len(loc),48):
        rows=t.loc[loc[j:j+48]]
        E,N=mo.xy(rows,years);r=np.hypot(E,N)
        support=(r.min(axis=1)>=350.)&(r.max(axis=1)<=1900.)
        result=np.repeat(support[:,None],3,axis=1)
        for S in detectors:
            dm=rows.dg.to_numpy()
            a=sm.experiment(S,np.stack([E,N],axis=2),dm,dm,seed+81033+j)
            result &=np.column_stack([sm.assess(a)['hard'],sm.assess(a,.7,18.,4.)['hard'],sm.assess(a,1.,12.)['hard']])
        t.loc[rows.index,['sm','sm18','sm12']]=result
def simulate(law,n,seed):
    tick=time.monotonic()
    LOCAL.mkdir(exist_ok=True,parents=True);HERE.mkdir(exist_ok=True,parents=True)
    path=LOCAL/f'{law}_{n}_{seed}.parquet'
    t=newpop(n,seed,law)
    if path.exists():
        a=pd.read_parquet(path);assert t.equals(a[t.columns])
        return a
    astrometry(t)
    af(t,seed);sky(t,seed)
    assert np.isfinite(t.to_numpy(float)).all()
    tmp=path.with_suffix('.tmp')
    t.to_parquet(tmp,compression='zstd',index=False)
    assert pd.read_parquet(tmp).equals(t)
    tmp.replace(path)
    print('saved',path.name,mo.shafile(path),round(time.monotonic()-tick,1),flush=True)
    return t
def losses(t):
    def afpass(h=30.,scale=1.):
        return (t.afmax<12)&(t.afresp*scale>=h)&(t.afhalf*scale>=5)&(t.afz>=12.)&(t.afsplit>=2.)
    ast=t.dc>=36.
    cf=t.margi>=.35
    uk=t.margk>=.15
    # A fading sky source outside our 15 arcsec imaging footprint cannot
    # be given a firm exclusion from this experiment alone. Keep a no-cut case.
    far=t.rc>15000.
    def stay(a=ast,g=afpass(),c=cf,k=uk,s=t.sm,out=far,fi=0.,fa=0.,fs=0.,fg=0.,fo=0.):
        loss=np.ones(len(t))
        for criterion,z in [(a,fa),(g,max(fg,fi)),(s,max(fs,fi)),(c,fi),(k,max(fi,.10)),(out,fo)]:
            loss=np.minimum(loss,np.where(criterion,z,1.))
        return loss
    v=dict(strict=stay(),af45=stay(g=afpass(45.)),half=stay(g=afpass(45.,.5),s=t.sm18),
           noaf=stay(g=False),noastro=stay(a=False),noimages=stay(g=False,s=False,c=False,k=False),
           noouter=stay(out=False),noK=stay(k=False),nosm=stay(s=False),nocfht=stay(c=False),
           red=stay(fg=.1021),allred=stay(fi=.1021),soft=stay(fi=.1021,fa=.01,fo=.01),
           ground=stay(fg=2./26),full=stay(fg=.03385),noex=np.ones(len(t)))
    for tag,x in [('01',.01),('05',.05),('20',.2)]:
        v['imaging'+tag]=stay(fi=x)
        v['every'+tag]=stay(fi=x,fa=x)
    return v
def summarise(t,law,n,seed):
    limits=colors.MASS
    i=np.searchsorted(limits,t.m2,side='right')-1
    nb=len(limits)-1
    cnt=np.bincount(i,minlength=nb)
    assert cnt.min()>=20 and cnt.max()-cnt.min()<=2
    def avg(v):return np.bincount(i,weights=np.asarray(v,float),minlength=nb)/cnt
    v=losses(t)
    tab=dict(lo=limits[:-1],hi=limits[1:],n=cnt)
    a=pd.read_csv(colors.LR);q=t.q.to_numpy()
    sed=np.where(q<=.23,1.,np.interp(q,a.q,a.lr_weakest_supportable))
    best=np.interp(q,a.q,a.lr_con_ucd_age_marg)
    w=joint.prior(t)
    for k,y in v.items():tab[k]=avg(w*y*sed)
    for k,opt in [('stable',dict(close='stable')),('all',dict(close='all')),('thermal',dict(ecc='thermal')),
                  ('low',dict(ecc='low')),('smooth',dict(close='smooth')),('beta',dict(ecc='beta')),
                  ('pericenter',dict(close='pericenter')),('pkg',dict(how='package')),('molusc',dict(close='molusc'))]:
        weight=joint.prior(t,**opt)
        tab[k]=avg(weight*v['strict']*sed)
        if k in ['stable','all','smooth']:tab[k+'_im05']=avg(weight*v['imaging05']*sed)
    for k,y in [('off',1.),('age',best),('sqrt',np.sqrt(sed))]:tab[k]=avg(w*v['strict']*y)
    for k,x in [('ast',t.dc>=36),('cf',t.margi>=.35),('uk',t.margk>=.15),('sm',t.sm),('outside',t.rc>15000.)]:
        tab['frac_'+k]=avg(x)
    z=pd.DataFrame(tab)
    assert np.isfinite(z).all().all()
    dest=HERE/f'orbit_{law}_{n}_{seed}.csv'
    z.to_csv(dest,index=False,float_format='%.13g')
    print('rates',law,n,seed,z.strict.mean(),z.red.mean(),z.half.mean(),flush=True)
if __name__=='__main__':
    for key in sys.argv[1].split(','):
        for seed in map(int,sys.argv[3].split(',')):
            n=int(sys.argv[2]);x=simulate(key,n,seed);summarise(x,key,n,seed)
