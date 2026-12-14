"""Signed CFHT difference flux, calibrated on field stars.

Uses the two previously inspected 2007 frames only. Re-estimates
uncertainties and takes no additional independent detection credit.
"""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
from scipy.stats import t as student
from unittest.mock import patch
import epic211_cfht as cf

OUT=cf.BASE/'validation/field_motion'
P=OUT/'cfht_sign.npz'
V=cf.RESULT
SEP=np.arange(7,48)/20.
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def store(path,b):
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.is_file():
        assert path.read_bytes()==b,path
    else:
        with path.open('xb') as f:f.write(b)
def table(filename,data):
    store(OUT/filename,data.to_csv(index=False,float_format='%.11g').encode())
def source():
    # Load previously acquired, SHA-checked exposures without a new request.
    sources=[]
    for n in [955441,955442]:
        d=json.loads((V/f'{n}.json').read_bytes())
        path=cf.DIR/f'{n}_0.083333.fits'
        assert path.exists() and sha(path)==d['sha256']
        with patch.object(cf,'cfht',lambda m:path):
            sources.append(cf.field(n))
    return sources

def measure(src,j):
    pair=[cf.fitfield(f,j)for f in src]
    z,s,q=cf.measure(pair)
    norm=np.sqrt(sum(p['w']*p['f']**2 for p in pair))
    assert (norm>0.).all()
    np.testing.assert_allclose(s/norm,q,rtol=1.e-12,atol=1.e-16)
    return np.column_stack((s,norm,*z)),pair

def validate(controls):
    # Use one weighted RMS summary per control and radius. Neighboring
    # sky angles and the two simultaneous exposures are correlated.
    n=len(controls)
    z=controls[:,:,:,0]
    sq=np.mean(z*z,axis=-1)
    avg=np.mean(z,axis=-1)
    mag=np.abs(z)
    scale=[]
    cols=[]
    for j,h in enumerate(SEP):
        # Conservative scale with a lower limit of 1.25. The bright
        # subset supplies a stress for counts close to the target.
        pool=sq[:,j]
        def width(pool):return np.sqrt(np.mean(pool)+2*np.std(pool,ddof=1)/np.sqrt(len(pool)))
        sc=max(1.25,width(pool),width(pool[-8:]))
        loo=[]
        for i in range(len(pool)):
            v=np.delete(pool,i)
            loo.append(max(1.25,width(v),width(v[-8:])))
        ratios=mag[:,j]/np.array(loo)[:,None]
        s=np.abs(avg[:,j])
        scale.append(sc)
        cols.append(dict(sep=h,n=n,full_rms=np.mean(pool)**.5,bright_rms=np.mean(pool[-8:])**.5,
            med_RMS=np.median(np.sqrt(pool)),lim=sc,med_bias=np.median(s),
            frac90=np.mean(ratios<=student.ppf(.95,df=4)),frac95=np.mean(ratios<=student.ppf(.975,df=4)),
            frac99=np.mean(ratios<=student.ppf(.995,df=4)),
            max_loo=ratios.max(),upper=np.mean((z[:,j]/np.array(loo)[:,None])>student.ppf(.975,df=4)),
            lower=np.mean((z[:,j]/np.array(loo)[:,None])<-student.ppf(.975,df=4))))
    return np.array(scale),pd.DataFrame(cols)

def build():
    src=source()
    cat=src[0][0]
    assert all(c.index.equals(cat.index) and np.array_equal(c.target,cat.target) for c,*_ in src)
    j=cat[cat.target].index.item()
    ids=cat[~cat.target].sort_values('count').index
    assert len(ids)==32 and j not in ids
    baseline,_=measure(src,j)
    old=pd.read_csv(V/'target_scores.csv.gz').query("case=='full'").sort_values(['sep','pa'])
    np.testing.assert_allclose(old[['z','z1','z2']],baseline[:,[0,2,3]],atol=1e-7)
    np.testing.assert_allclose(old.ratio,baseline[:,0]/baseline[:,1],atol=1e-8)
    print('Reproduced original target map',len(old),flush=True)
    with patch.object(cf,'GOOD',cf.RAD<=14.),patch.object(cf,'SEP',SEP):
        rr,pa=cf.grid()
        def score(z):return measure(src,z)[0].reshape(len(SEP),len(cf.PHI),4)
        controls=np.array([score(k) for k in ids])
        scale,df=validate(controls)
        print('Minimum angular coverage',df[['frac90','frac95','frac99']].min().to_dict(),flush=True)
        table('control_width.csv',df)
        tgt,ps=measure(src,j)
        # Use 6 bright real PSFs and an offset of half a position-angle
        # cell to test recovery after the simultaneous nuisance projection.
        thr=[]
        for idx in ids[-7:]:
            numer=0
            for f,p in zip(src,ps):
                signal=np.where(cf.RAD<7.,f[2][idx],0.)
                signal/=signal.sum()
                inj=cf.bank(signal,p['z'],p['cd'],pa+2.5,rr)
                numer+=np.sum(p['pr']*inj*p['inv'],axis=-1)*p['f']**2
            thr.append((numer/tgt[:,1]**2).reshape(len(SEP),len(cf.PHI)))
        thr=np.array(thr)
        ref=tgt.reshape(len(SEP),len(cf.PHI),4)
        gain=thr.min(axis=(0,2))
        print('Throughput min, median',gain.min(),np.median(thr),flush=True)
        summary=df[['sep','lim']].copy()
        for name,y in [('min',gain),('med',np.median(thr,axis=(0,2))),('p05',np.quantile(thr,.05,axis=(0,2)))]:
            summary['transfer_'+name]=y
        for name,q in [('min',0),('med',.5),('max',1)]:
            summary['z_'+name]=np.quantile(ref[:,:,0],q,axis=1)/scale
            summary['limit5_'+name]=2.5*np.log10(np.quantile(ref[:,:,1],q,axis=1)*gain/(5*scale))
        table('target_width.csv',summary)
        out=dict(sep=SEP,pa=cf.PHI,ids=ids.to_numpy(),control=controls,scale=scale,
                 target=ref,transfer=thr,idx=np.array(ids[-7:]),counts=cat.loc[ids,'count'].to_numpy())
        if P.exists():
            with np.load(P)as f:
                assert set(out)==set(f.files)
                for name,z in out.items():np.testing.assert_allclose(f[name],z,atol=1.e-8,rtol=1.e-10)
        else:np.savez_compressed(P,**out)
        print(sha(P),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    build()
