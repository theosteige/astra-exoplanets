"""Signed response experiments on background red stars.

A comparison star is one calibration unit regardless of how many trajectories
or CCDs are projected. These are tests of the assumed line profile and noise,
not measurements of the orbit distribution in the field.
"""
import epic211_red_af as af
import epic211_sky_detect as sm
from epic211_cool import *
from pathlib import Path
REP=af.REP
def pool():
    # Test angular tracks from the same proposed population without using
    # the target's light curve, image scores, or putative planet likelihood.
    sets=[]
    for label in ['ultra','normal']:
        t=pd.read_parquet(COOL/f'{label}.parquet')
        s=t[(t.m2<.170)&(t.minimum>15.)&(t.maximum<600.)].copy()
        sets.append(s.assign(sample=label))
    a=pd.concat(sets).reset_index(drop=True)
    return a
def choose(t,sid,n):
    # Equalized sampling in angular and brightness ranges. No selection on
    # the actual comparison star's delivered contrast, orbit score or RUWE.
    rng=np.random.default_rng(int(sid)^109151)
    r=np.sqrt(t.minimum*t.maximum)
    p=np.digitize(r,[55.,110.,230.])+4*np.digitize(t.dg,[4.,5.,6.])
    j=[]
    for k in range(16):
        v=np.where(p==k)[0]
        if len(v):j.extend(rng.choice(v,n,replace=False))
    return t.iloc[j]
def paths(group,count=2):
    g,d=af.load(group)
    gs,files=af.read(group)
    assert np.array_equal(g.index,gs.index)
    arr=np.load(modelpath('full',True))
    sky=np.concatenate([b for x in files for b in sm.extract(g.index.to_numpy(),x)])
    tab=pool();rows=[];smrows=[]
    started=time.monotonic()
    for number,sid in enumerate(g.index):
        u=d[d['sid']==sid]
        u=u[u['full']&(dates(u)>START)]
        ny=len(np.unique(u['tid']))
        v,x,y=sm.clean(sky[sky['sid']==sid],g)
        for mode in ('full','simple'):
            if len(v)<25:
                smrows.append(dict(sid=sid,n=len(v),mode=mode,sign=0))
                continue
            m=sm.map_one(v,g,x,y,mode)
            for sign in (1,-1):smrows.append(dict(sid=sid,n=len(v),mode=mode,sign=sign,**sm.select(m,sign)))
        if ny<25:continue
        raw=setup(u,g,arr)
        cf=setup(u,g,arr,cc=1.25)
        s=primary(raw)
        f=primary(cf,window_floor=.02)
        idx=choose(tab,sid,count)
        east,north=xy(idx,(dates(u)-1342.53)/365.25)
        rh=np.hypot(east,north)
        aa=np.degrees(np.arctan2(east,north))
        for k,obj in enumerate(idx.itertuples(index=False)):
            r=rh[k];pa=aa[k]
            values=dict(sid=sid,n=ny,i=obj.i,origin=obj.sample,rmin=r.min(),rmax=r.max(),dg=obj.dg,weak=obj.weak_dg)
            for name,dat,p,mode,gap in [('base',raw,s,'base',obj.dg),('faint',cf,f,'color',obj.weak_dg)]:
                # Compare both the ideal linearized response and the measured
                # non-linear injection made 2.5 deg from the tested orientation.
                rv=10.**(-.4*gap)
                base=np.array(direction(p,r,pa))
                values[name+'_linear']=rv*base[0]/base[3] if abs(base[3])>1.e-18 else np.nan
                other=[('clean',base)]
                for sign in (1,-1):
                    gen=np.random.default_rng([int(sid),k])if mode=='color'else None
                    t=inject(dat,s,r,pa+2.5,sign*rv,mode,gen)
                    other.append(('pos'if sign>0 else'neg',direction(t,r,pa)))
                for side,a in other:
                    for prefix,val in zip(('z','e','l'),a):
                        values['_'.join((name,side,prefix))]=val
            rows.append(values)
        if number%20==0:print(group,number,len(rows),round(time.monotonic()-started,1),flush=True)
    out=pd.DataFrame(rows)
    assert set(out.sid)<=set(g.index)
    assert np.isfinite(out.select_dtypes('number')).all().all()
    out.to_csv(REP/f'af_paths_{group}.csv.gz',index=False,float_format='%.10g',compression={'method':'gzip','mtime':0})
    pd.DataFrame(smrows).to_csv(REP/f'sm_peaks_{group}.csv',index=False,float_format='%.10g')
    report(out)
def report(out):
    for key in ['base','faint']:
        for s in ('z','e','l'):
            a=out[f'{key}_clean_{s}']
            p=out[f'{key}_pos_{s}']
            m=out[f'{key}_neg_{s}']
            print(key,s,len(a),np.round(np.quantile(a,[0,.01,.25,.5,.75,.99,1]),2),
                  np.round(np.quantile(.5*(p+m)-a,[.01,.5,.99]),2))
if __name__=='__main__':paths(sys.argv[1])
