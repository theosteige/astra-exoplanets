"""Signed localizations, time-shift controls and same-cadence source injections."""
from types import SimpleNamespace
import sys,numpy as np,pandas as pd
from fill_pixels_access import authorize,roster,load,OUT,PLAN,read,emit,save,TARGET,CTRL,T0,DUR,DEPTH
from fill_pixels_model import (masks,window,calibrate,precision,predict,gain,measure,instrument,
    apertures,stack,phase,CAD)

NEAR=[('target',T0,DUR),('bright',2351.3241,.0687),('first_pair',2317.263148166,.12),('pointing',2334.883619086,.20577)]
MODES=[('primary',3.,5,.08),('short',1.7,5,.08),('long',5.,5,.08),
       ('cubic',3.,3,.08),('joint',3.,5,0.),('shrink',3.,5,.4)]


def controls(cam,out):
    known=roster()[1]
    hold=masks(cam)
    scores=[]
    for r in known.itertuples():
        blocks=[]
        for j in range(-5,80):
            tc=r.epoch+j*r.period
            if tc<cam.t[0]or tc>cam.t[-1]:continue
            a=window(cam,tc,r.duration,hold,r.source)
            tag=dict(epic=cam.epic,planet=r.source,cycle=j,tc=tc)
            if a is None:
                out['known'].append(dict(**tag,status='insufficient'))
                continue
            z=calibrate(a)
            blocks.append(z)
            for sign in (1,-1):
                ans=measure(z,sign*z.delta)
                out['known'].append(dict(**tag,sign=sign,status='measured',support=z.support,**ans))
        if not blocks:continue
        v=stack(blocks)
        for sg in (1,-1):
            out['known_stack'].append(dict(planet=r.source,sign=sg,n=v['n'],score=sg*v['score'],depth=sg*v['ppm'],err=v['error']))
        scores.append(v['score'])
        print('Control',r.source,v,flush=True)
    return scores


def trials(cam,hold,out):
    j,=np.where(cam.cad==110420)[0]
    offset=T0-cam.t[j]
    for reset in cam.reset:
        c=reset+3
        tag=dict(cadence=c,reset=reset)
        if c==110420 or not np.all(np.isin(reset+np.arange(1,6),cam.cad)):continue
        i=np.searchsorted(cam.cad,c);t=cam.t[i]+offset
        if abs(t-T0)<.4:continue
        a=window(cam,t,DUR,hold,role='null')
        if a is None:continue
        z=calibrate(a)
        for sign in (1,-1):
            d=sign*z.delta
            null=gain(precision(z,.08),d,z.prf0)
            out['null'].append(dict(**tag,tc=t,sign=sign,score=null[0],estimate=null[1],err=null[2],coverage=z.support))
            # A uniform fractional loss of the observed stellar template at
            # the exact block positions. The excluded region has zero fit weight.
            injected=d+DEPTH*z.ref
            answer=measure(z,injected)
            out['injected'].append(dict(**tag,tc=t,sign=sign,**answer))
            if sign==1:
                for axis,move in [('x+',(.75,0.)),('x-',(-.75,0.)),('y+',(0.,.75)),('y-',(0.,-.75))]:
                    q=d+DEPTH*predict(z,move)
                    # Fit from the stellar origin on each injected trial.
                    ans=measure(z,q)
                    out['displaced'].append(dict(**tag,tc=t,axis=axis,dx=move[0],dy=move[1],
                        error_pix=np.linalg.norm(np.array([ans['off_x'],ans['off_y']])-move),**ans))


def differential(z,mode,out):
    cam=z.cam
    for j,h in enumerate(z.h):
        out['timing'].append(dict(model=mode,cadence=z.core[j],time=z.times[j],profile=h,position1=z.position[j,0],
                position2=z.position[j,1],weight=z.mult[j],flux=z.raw[j].sum(),model_flux=z.model[j].sum()))
    for i,(x,y) in enumerate(cam.grid):
        out['image'].append(dict(model=mode,x=x,y=y,pipeline=cam.mask[i],r=cam.radius[i],
                 total=z.ref[i],prf=z.prf0[i],deficit=z.delta[i],error=np.sqrt(z.cov[i,i])))
    if mode=='primary':
        for i,c in enumerate(z.cov):
            for j,v in enumerate(c):
                out['cov'].append(dict(i=i,j=j,value=v))


def neighbors(z,tag,shrink,out):
    cat=read(PLAN/'neighbors.csv')
    w=precision(z,shrink)
    center=gain(w,z.delta,z.prf0)[0]
    for r in cat[cat.radius>0].itertuples():
        pm=np.nan_to_num([r.pmra,r.pmdec])
        scale=np.array([np.cos(np.radians(r.dec)),1.])
        sky=np.array([r.ra,r.dec])+(z.cam.epoch-2017.5)*pm/3.6e6/scale
        disp=np.array(z.cam.wcs.world_to_pixel_values(*sky))-z.cam.ref
        # Allow the neighboring source to lose any amount of positive light.
        # Also test a square ±0.2 pixel uncertainty grid in both coordinates.
        fits=[]
        for dx in (-.2,0.,.2):
            for dy in (-.2,0.,.2):
                profile=predict(z,disp+np.array([dx,dy]))
                score,ppm,_=gain(w,z.delta,profile)
                fits.append((score,dx,dy,ppm,profile.sum()/z.norm))
        best=max(fits)
        out['neighbors'].append(dict(**tag,source_id=str(r.source_id),sep=r.radius,norm=best[-1],
          dx=disp[0],dy=disp[1],bestx=best[1],besty=best[2],score=best[0],z0=center,
          preference=max(center,0.)**2-max(best[0],0.)**2))


def candidate(cam,out):
    hold=masks(cam)
    for name,t,d in NEAR:
        for mode,w,degree,shrink in MODES:
            if name!='target'and mode!='primary':continue
            z=window(cam,t,d,hold,role='single' if name=='target'else'comparison',span=w,degree=degree)
            tag=dict(name=name,tc=t,duration=d,model=mode,span=w,degree=degree,shrink=shrink)
            if z is None:
                out['models'].append(dict(**tag,status='insufficient'));continue
            calibrate(z)
            for sg in (1,-1):
                ans=measure(z,sg*z.delta,shrink,wide=True)
                out['models'].append(dict(**tag,sign=sg,status='measured',support=z.support,**ans))
                if sg==1 and name=='target':
                    print('Target',mode,ans['score'],ans['ppm'],ans['off_x'],ans['off_y'],flush=True)
            for a in apertures(z):
                out['apertures'].append(dict(**tag,**a))
            if name!='target':continue
            differential(z,mode,out)
            neighbors(z,tag,shrink,out)
            if mode=='primary':
                for skip in z.core:
                    trial=window(cam,t,d,hold,omit=skip)
                    if trial is None:out['deletions'].append(dict(cadence=skip,status='insufficient'));continue
                    y=measure(calibrate(trial),wide=True)
                    out['deletions'].append(dict(cadence=skip,status='measured',**y))
    trials(cam,hold,out)


def assess(x):
    m=x['models'];p=m[(m.name=='target')&m.sign.eq(1)]
    r=p[p.model.eq('primary')].iloc[0]
    a=x['apertures']
    u=a[(a.name=='target')&a.model.eq('primary')&a.aperture.isin(('primary','broad','pipeline'))]
    g=x['injected']
    delta=g[['off_x','off_y']].to_numpy()
    bias=np.nanmedian(delta,axis=0)
    spread=np.linalg.norm(delta-bias,axis=1)
    loc=np.array([r.off_x,r.off_y])-bias
    q95=float(np.quantile(spread,.95))
    med=np.linalg.norm(loc)
    y=x['displaced']
    n=x['null']
    w=x['known_stack']
    z=x['deletions']
    nc=x['neighbors']
    companion=nc[(nc.model.eq('primary'))&(nc.sep<30.)]
    conditions=dict(known=len(w)==4 and (w[w.sign.eq(1)].score>=4.).all(),
        signal=r.score>=5. and r.emp_score>=4.,apertures=len(u)==3 and (u.score>=3.).sum()>=2,
        coverage=r.support>=.65 and len(z)>=3 and z.status.eq('measured').all()and z.score.min()>=3.,
        variants=((p.score>=3.)&(p.offset_pix<1.)).sum()>=4,
        null=int(n.cadence.nunique())>=45 and (n.score>=r.score).sum()<=1,
        injection=(g.score>=4.).mean()>=.65 and q95<1.,
        displacement=(y.error_pix<.45).mean()>=.65,
        offset=med<=max(.30,q95) and med<.70,
        neighbors=len(companion)>=2 and companion.preference.min()>=12.)
    return dict(criteria={k:bool(v)for k,v in conditions.items()},eligible=bool(all(conditions.values())),
        candidate_score=float(r.score),depth_ppm=float(r.ppm),template_score=float(r.emp_score),
        post_reset_trials=n.cadence.nunique(),null_larger=int((n.score>=r.score).sum()),
        signed_score_pooled_fraction=float((1+(n.score>=r.score).sum())/(1+len(n))),
        injected_fraction=float((g.score>=4.).mean()),median_recovered=float(g.ppm.median()),
        displaced_fraction=float((y.error_pix<.45).mean()),
        basis='Kepler detector pixels, x column and y row',raw_offset=[float(r.off_x),float(r.off_y)],
        bias=bias.tolist(),corrected=loc.tolist(),radius_pix=float(med),percentile95_pix=q95,
        alternative='Single-star discovery diagnostic only. A separate sealed test is required.')


def run(digest):
    authorize(digest)
    raw={k:[]for k in ('geometry','known','known_stack','models','apertures','neighbors','image','timing','cov',
                            'deletions','null','injected','displaced')}
    for e in (CTRL,TARGET):
        cam=load(e)
        raw['geometry'].append(instrument(cam))
        if e==CTRL:controls(cam,raw)
        else:candidate(cam,raw)
    data={name:pd.DataFrame(rows)for name,rows in raw.items()}
    for name,q in data.items():
        emit(OUT/(name+('.csv.gz'if name in ('displaced','cov')else'.csv')),q)
    result=assess(data);save(OUT/'verdict.json',result)
    print(result,flush=True)


if __name__=='__main__':run(sys.argv[1])
