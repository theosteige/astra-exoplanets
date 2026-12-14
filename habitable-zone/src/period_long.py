"""Additional discovery pass with a longer input buffer for sectors 97 and 98.

Never overwrite the first run. The only change to the sector preprocessor is
a maximum length check. Verify the source before reading science data and
compare all unaffected arrays, including the resulting Fourier coefficients.
"""
from __future__ import annotations
import inspect,sys,json,io,time,shutil
from functools import lru_cache
from unittest.mock import patch
import pandas as pd,numpy as np
from whiten import mad,delta,center,clean,STEP,DT,rfft,next_fast_len,maximum_filter1d,uniform_filter1d
import whiten as wh,period_refine as fine,period_grid as pg,period_rebuild as rebuild,period_batch as batch
import coherent_plan as cp,recovery
from coherent_plan import H,W,D,ROOT,js,freeze
SOURCE=D/'long_sectors.json'

def make_part(m,t,f,s,n,d0,mask=(),inject=None,channel='blend'):
    if len(t)<500:return
    ix=np.rint((t-t[0])/STEP).astype('i')
    if ix.max()>11200 or ix.max()<450:return
    if len(mask):
        for p,b,dh in mask:
            n=np.where(abs(delta(t,p,b))<dh/24*.85,0.,n)
    weight=np.bincount(ix,weights=n/4)
    ma=weight>.45
    if sum(ma)<450:return
    ref=np.median(t-ix*STEP)
    times=ref+np.arange(len(ma))*STEP
    # Apply synthetic signals before detrending. Blend contamination attenuates SAP.
    crowd=m.get('CROWDSAP',1.)
    crowd=np.clip(float(crowd),.20,1.) if crowd and np.isfinite(crowd) else 1.
    inj=0.
    if inject:
        p,b,d,a=inject
        inj=a*np.mean([np.clip((.5-abs(delta(t+v*STEP,p,b))/d)/.16,0.,1.)for v in [-.375,-.125,.125,.375]],axis=0)
    length=int(np.clip(9*d0*180,91,451))|1
    def chan(arr,dil):
        raw=center(arr)/dil-inj
        x=np.bincount(ix,weights=raw*n*.25)/np.maximum(.25,weight)
        return clean(x,ma,length)
    pc,pn=chan(f,1.)
    sc,sn=chan(s,crowd)
    if channel=='pdc':y,sd=pc,pn
    elif channel=='sap':y,sd=sc,sn
    else:
        # Avoid completely transferring a cotrending spike or a pointing ramp.
        # Both signs receive identical treatment.
        diff=pc-sc
        blend=.55*pc+.45*sc
        amp=np.maximum(np.abs(blend)-.43*np.maximum(abs(diff)-1.35*max(pn,sn),0.),0.)
        y=np.sign(blend)*amp
        sd=max(10.,mad(np.diff(y)[ma[:-1]&ma[1:]])/np.sqrt(2.))
    y*=ma
    sig=max(sd,mad(y[ma]))
    y=np.clip(y,-max(7.5*sd,3*sig),max(7.5*sd,3*sig))*np.minimum(weight,1.)
    # Zero-pad so the two boundaries do not share a template. Estimate the
    # broad component with bounded smoothing and downweight spectral lines.
    N=next_fast_len(len(y)+960,real=True)
    F=rfft(y,N)
    power=(np.abs(F)/sd)**2/max(weight.sum(),1.)
    broad=uniform_filter1d(np.minimum(power,14.),size=29,mode='reflect')
    narrow=uniform_filter1d(power,size=5,mode='reflect')
    lines=maximum_filter1d(power,size=3,mode='reflect')*.16
    spec=np.maximum.reduce([np.full_like(power,.90),broad,narrow*.52,lines])
    # Baseline removal and downweighting timescales longer than ~6 durations.
    freq=np.arange(len(F))/(N*STEP)
    inv=(1.-np.exp(-(freq*d0*5.6)**2))/spec
    return dict(m=m,t=times,w=weight,sd=sd,N=N,G=F*inv,inv=inv,
        g=np.arange(np.ceil(times[0]/DT),np.floor(times[-1]/DT)+.1)*DT)

def audit_source():
    old=inspect.getsource(wh.make_part).strip()
    new=inspect.getsource(make_part).strip()
    assert old.count('ix.max()>10000')==1
    assert old.replace('ix.max()>10000','ix.max()>11200')==new

def prepare(r,data):
    rebuilt=[];res=[]
    for x in data:
        m,t,*_=x
        args=(*x,r.td/24);kw={'mask':wh.CONTROL_MASK.get(r.tic,())}
        wide=make_part(*args,**kw)
        old=wh.make_part(*args,**kw)
        if old is not None:
            assert wide is not None and old.keys()==wide.keys()
            for k in old:
                if k!='m':np.testing.assert_array_equal(wide[k],old[k],err_msg=k)
        elif wide is not None:
            assert m['SECTOR']in (97,98) and np.rint((t[-1]-t[0])/STEP)>10000
        if wide is not None:rebuilt.append(wide)
        res.append((int(m['SECTOR']),int(len(t)),int(old is not None),int(wide is not None)))
    return rebuilt,res
@lru_cache(None)
def correction():
    audit_source()
    stars=pg.stars()
    fixes=[];check=[]
    for r in stars[stars.wave.isin(['control','cache'])].itertuples(index=False):
        if not (cp.unpack(r.sectors)-cp.unpack(r.reserve))&{97,98}:continue
        data=cp.read(r)
        for m,t,*rest in data:
            if m['SECTOR'] not in (97,98) or not len(t):continue
            ticks=int(np.rint((t[-1]-t[0])/STEP))
            check.append([r.tic,m['SECTOR'],ticks])
            if ticks>10000:fixes.append(r.tic)
    return check,sorted(set(fixes))

@lru_cache(None)
def verify():
    check,fix=correction()
    s=fine.signature()
    meta=dict(allocation=pg.BASE,order=rebuild.ORDER,buffer=11200,inputs={str(f.relative_to(ROOT)):H(f) for f in
                 [ROOT/'src'/k for k in ['whiten.py','period_rebuild.py','period_long.py','period_refine.py','period_window.py']]},
              discovery=s,changes=fix,checked=check,
              rule='One supplemental rerun per affected cached direction. The longer limit is used throughout the restored stream. Where a sector was too long in the first pass, use the complete result for selection even when weaker. Do not count the first pass as independent or combine it with the second.')
    if not SOURCE.is_file():
        assert sys.argv[1]=='seal'
        freeze(SOURCE,js(dict(meta,utc=cp.current())))
    ref=json.loads(SOURCE.read_bytes());ref.pop('utc')
    assert ref==meta
    return H(SOURCE)
def schedule(mode,group=0):
    verify()
    if mode=='repair':
        df=pg.stars()
        return df[df.tic.isin(correction()[1])]
    if mode=='extended':
        df=rebuild.sequence();return df[df.batch==group]
    raise ValueError(mode)

def product(mode,tic):return W/mode/(str(tic)+'.npz')
def get(path,r):
    with np.load(path)as z:
        meta=json.loads(z['meta'].tobytes())
        assert meta['tic']==r.tic and meta['long']==verify() and meta['input']==r.hash
        assert z['raw'].shape[1]==9 and z['v'].shape[1]==len(fine.KEYS)
        a=pd.DataFrame(z['v'],columns=fine.KEYS)
        assert np.isfinite(z['v']).all()and np.isfinite(z['raw']).all()
        return meta,a
def run(mode,group=0,low=1,high=10000):
    df=schedule(mode,group)
    pg.library()
    for ix,r in enumerate(df.itertuples(index=False)):
        priority=int(getattr(r,'priority',ix+1))
        if priority<low or priority>high:continue
        out=product(mode,r.tic)
        if out.exists():get(out,r);continue
        if not cp.lc.path(r.tic).is_file():
            print('unavailable',priority,r.tic,flush=True);continue
        assert shutil.disk_usage('.').free>8*2**30
        data=cp.read(r);start=time.monotonic()
        parts,checks=prepare(r,data)
        if mode=='repair':assert any(accepted>old for m,n,old,accepted in checks)
        peaks,n,ntest=pg.coarse(r,parts,**batch.PARAMS)
        info=dict(tic=r.tic,input=r.hash,long=verify(),coverage=checks,widths=ntest,phases=n)
        # Reuse the verified templates instead of reevaluating sector spectra.
        with patch.object(pg,'prepare',return_value=parts):
            x=fine.measure(r,data,peaks)
        if r.check:
            nm,p,t,d=recovery.ACTUAL[r.tic]
            q=recovery.evaluate(x,p,t,d/24,1,recovery.epochs(data,p,t,d/24))
            info['control']={k:float(v)if np.isfinite(v)else None for k,v in q.items()}
        buf=io.BytesIO()
        np.savez_compressed(buf,v=x.to_numpy(dtype='float64'),raw=peaks,meta=np.frombuffer(js(info),'u1'))
        freeze(out,buf.getvalue())
        get(out,r)
        print(mode,priority,r.tic,n,round(time.monotonic()-start,2),
              [round(float(x[x.sign==s].score.max()),3)for s in [1,-1]],info.get('control',{}).get('rank','-'),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    if sys.argv[1]=='seal':print(verify(),correction()[1])
    else:run(sys.argv[1],*map(int,sys.argv[2:]))

