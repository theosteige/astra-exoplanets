"""Orthogonal spatial test of eclipse origins. Permit each alternative
source to lose an arbitrary amount of light, independently each visit.
Measure residual target brightness after removing that spatial direction.
This is a conditional diagnostic. It is NOT an independent posterior prior.
"""
from multi_empirical import *
from astropy.table import Table
from astropy.time import Time
from types import SimpleNamespace
from pathlib import Path
from scipy.stats import norm
from functools import lru_cache
from time import monotonic
@lru_cache(8)
def ticpos(t):
    f=next((U/'validation'/str(t)).glob('*_main_tic_1_*_stars.csv'))
    m=pd.read_csv(f,dtype={'ID':str})
    x=Table.read(f'data/validation/{t}/tic.ecsv').to_pandas()
    x['ID']=x.ID.astype(str)
    j=m[(m.tdepth>0)|(m['sep (arcsec)']<12.)]
    return j.merge(x[['ID','pmRA','pmDEC']],on='ID',how='left').fillna({'pmRA':0,'pmDEC':0})
def targets(t,ff):
    a=ps.catalog(t)
    test=[]
    rows=ticpos(t)
    for r in rows.itertuples():
        if r.ID==str(t):continue
        tag='tic'
        v=a[a.ID==r.ID]
        if v.empty:
            dt=a.ref_epoch-2000.
            cosd=np.cos(np.radians(r.dec))
            sep=np.hypot(3600.*(a.ra-r.ra)*cosd-dt*r.pmRA/1000.,3600.*(a.dec-r.dec)-dt*r.pmDEC/1000.)
            if np.nanmin(sep)<.8:
                v=a.loc[[np.nanargmin(sep)]]
                tag='match'
            else:tag='propagate'
        if tag=='propagate':
            b=rows.iloc[0];yr=np.array([Time(2457000.+u.tc,format='jd',scale='tdb').jyear for u in ff])
            e=(r.ra-b.ra)*3600.*np.cos(np.deg2rad(b.dec))+(yr-2000.)*(r.pmRA-b.pmRA)/1000.
            n=(r.dec-b.dec)*3600.+(yr-2000.)*(r.pmDEC-b.pmDEC)/1000.
            sid='-'
        else:
            sid=v.id.iat[0]
            e,n=cat_offsets(ff,dict(id=sid))
        test.append(dict(ID=str(r.ID),sid=sid,method=tag,T=r.Tmag,e=e,n=n,req=r.tdepth))
    for r in a[(a.r<12)&~a.primary].itertuples():
        if any(q['sid']==r.id for q in test):continue
        e,n=cat_offsets(ff,dict(id=r.id))
        test.append(dict(ID=r.id,sid=r.id,method='gaia',T=r.mag,e=e,n=n,req=cand(t).depth*1e-6*10**(.4*(r.mag-a.mag.iat[0]))))
    return test
def contrast(ff,source,rng,cal='emp',ntrial=32768,swap=False):
    stats=[];sims=[]
    for j,u in enumerate(ff):
        h=at(u,0.,0.,cal)
        p=at(u,source['e'][j],source['n'][j],cal)
        if swap:h,p=p,h
        Q=u.Q
        a=h-p*((p@Q@h)/max(p@Q@p,1.e-20))
        z=Q@a
        gain=a@z
        assert gain>0.
        amp=z@u.f
        v=u.control@z
        stats.append([gain,amp,np.mean(v),np.var(v,ddof=1),robust(v)**2,len(v),u.s])
        sims.append(v[rng[j]])
    gain,am,mu,var,rm,nctrl,secs=np.array(stats).T
    # Repeated visits in a sector can share the background noise. Report
    # both independent-epoch and perfectly correlated within-sector limits.
    y=am.sum();c=mu.sum();sd=np.sqrt(var.sum())
    sd2=np.sqrt(sum(np.sqrt(var[secs==s]).sum()**2 for s in np.unique(secs)))
    sig=np.sqrt(gain.sum())
    tol=max(sd,sig)
    syn=np.array(sims).sum(0)
    keep=[]
    for s in np.unique(secs):
        z=secs!=s
        if not z.any():continue
        keep.append((am[z]-mu[z]).sum()/np.sqrt(max(var[z].sum(),gain[z].sum())))
    return dict(ppm=y/gain.sum(),err=tol/gain.sum(),z=y/sig,zcal=(y-c)/sd,
            zfloor=(y-c)/tol,zsector=(y-c)/max(sd2,sig),zmin=min(keep,default=np.nan),
            zoff=c/tol,p=(1+(syn>=y).sum())/(1+len(syn)),mincontrols=int(min(nctrl)))
def measure(t,mode,how,cal='emp',ntrial=32768):
    ff=prepall(t,mode,how)
    test=targets(t,ff)
    rng=np.random.default_rng(95120)
    rows=[]
    rid=[rng.integers(len(u.control),size=ntrial)for u in ff]
    for source in test:
        f=contrast(ff,source,rid,cal=cal)
        other=contrast(ff,source,rid,cal=cal,swap=True)
        r=np.hypot(source['e'],source['n'])
        rows.append(dict(tic=t,mode=mode,how=how,cal=cal,ID=source['ID'],sid=source['sid'],T=source['T'],req=source['req'],method=source['method'],
                medsep=np.median(r),minsep=min(r),maxsep=max(r),east=np.median(source['e']),north=np.median(source['n']),**f,
                **{'alt_'+k:v for k,v in other.items()}))
    return pd.DataFrame(rows)
def run(t):
    x=[]
    for mode,how,cal in [('motion','mix','emp'),('motion','empirical','emp'),('motion','mix','lib'),('sky','mix','emp'),('quad','mix','emp'),('curve','mix','emp'),('raw','mix','emp')]:
        q=measure(t,mode,how,cal)
        x.append(q)
        pd.concat(x).to_csv(SP/f'{t}_nulling.csv',index=False)
        print(t,mode,how,cal,len(q),q.nsmallest(2,'zfloor')[['ID','medsep','zfloor','zmin','p','alt_zfloor']].round(4).to_dict('records'),flush=True)
if __name__=='__main__':
    for t in map(int,sys.argv[1:]):run(t)

