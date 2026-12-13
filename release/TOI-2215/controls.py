"""Test for simultaneous dips on the Sector 13 camera and at shifted phases.

All series use the same timestamp vector, aligned to target exposures by
CADENCENO. The two known clocks are projected out locally for ALL stars,
even though their transits are expected only on the target. This puts the
comparisons through the same effective time weights as far as gaps permit.
"""
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[k]="1"
from pathlib import Path
import argparse,json,io,hashlib
import numpy as np
import pandas as pd
from audit import HERE,require
import measure as m
A=HERE/'inputs'
def load():
    meta=json.loads((A/'peer13.json').read_text())
    choices=[r['tic']for r in meta['pool']if r['arcmin']>8.][:64]
    require([r['tic']for r in meta['files']]==[425561347]+choices,'control selection')
    data=[r for r in meta['files']if r['state']=='delivered']
    require(all(r['camera']==1 and r['ccd']==3 for r in data),'wrong CCD')
    with np.load(A/'peer13.npz')as d:
        t=d['time'];ids=d['tic'];flux=d['flux']
        require(ids.tolist()==[r['tic']for r in data],'ID mismatch')
        require(len(np.unique(d['cadence']))==len(t),'duplicate cadence')
    with np.load(A/'s0013.npz')as z:
        ok=z['QUALITY']==0
        np.testing.assert_array_equal(z['TIME'],t)
        for j in (0,1):np.testing.assert_array_equal(z[meta['fields'][j]][ok],flux[0,ok,j])
    return meta,t,ids,flux

def exposure_check(meta,t,ids,flux):
    from archive_http import archive_session
    from astropy.io import fits
    session=archive_session()
    with np.load(A/'peer13.npz')as d:cad=d['cadence']
    j=0
    for info in meta['files']:
        if info['state']!='delivered':continue
        require(info['url'].startswith('https://archive.stsci.edu/hlsps/qlp/s0013/'),'host')
        r=session.get(info['url'],timeout=(20,90));r.raise_for_status()
        require(hashlib.sha256(r.content).hexdigest()==info['sha256'],'changed archive product')
        with fits.open(io.BytesIO(r.content),memmap=False)as h:
            hdr=h[0].header
            require(tuple(int(hdr[c])for c in ('TICID','SECTOR','CAMERA','CCD'))==(ids[j],13,1,3),'header')
            a=h[1].data
            out=np.full_like(flux[j],np.nan)
            _,x,y=np.intersect1d(cad,a['CADENCENO'],return_indices=True)
            require(np.nanmax(abs(a['TIME'][y]-t[x]))<.002,'cadence timing alignment')
            use=(a['QUALITY'][y]==0)&np.isfinite(a['TIME'][y])
            for i,col in enumerate(meta['fields']):out[x[use],i]=a[col][y[use]]
            np.testing.assert_array_equal(out,flux[j])
        j+=1
        if j%16==0:print('Archive comparisons checked',j,flush=True)
    print('Verified QLP fluxes for',j,'stars including target')

def analysis(t):
    q=m.body(0);dt=m.metadata['13']['exposure_day']
    prior=np.stack([m.template(b,m.delta(t,b.period,b.epoch),dt)for b in (m.body(1),m.body(2))],axis=1)
    def single(flux,cy,shift):
        x=t-(q.epoch+cy*q.period+shift)
        valid=(np.abs(x)<3*q.days)&np.isfinite(flux)&(flux>0)
        if min(np.sum(valid&(x<-.6*q.days)),np.sum(valid&(x>.6*q.days)))<6:
            return np.nan,np.nan
        if np.sum(valid&(abs(x)<.5*q.days))<4:return np.nan,np.nan
        r=x[valid]
        g=m.template(q,r,dt)
        X=np.c_[np.ones(len(r)),r,prior[valid]]
        w=g-X@np.linalg.lstsq(X,g,rcond=1.e-10)[0]
        info=w@w
        if info<1.:return np.nan,np.nan
        y=flux[valid]
        # In this linear check each visit has its own intercept, slope
        # and free amplitudes for overlaps with the two previous signals.
        return float(-1.e6*(w@(y/np.median(y)-1.))/info),float(info)
    def pair(y,shift):
        a,x=single(y,-27,shift);b,z=single(y,-26,shift)
        return {'first':a,'second':b,'mean':(a+b)*.5,'i1':x,'i2':z}
    return pair

def calculate(meta,t,ids,flux):
    clocks=m.body(0);pair=analysis(t)
    shots=[];time=[];sums=[]
    for j,field in enumerate(meta['fields']):
        trial=[]
        for r,tic in enumerate(ids):
            trial.append(dict(field=field,tic=int(tic),**pair(flux[r,:,j],0.)))
        shots+=trial
        target=trial[0]
        # Fixed four-sector period and shape, one pair every ~30 min
        # along a complete cycle. Do not maximize at the central phase.
        for k in range(-342,342):
            shift=clocks.period*k/684
            a=pair(flux[0,:,j],shift)
            a.update(field=field,step=k,hours=24*shift,comparable=bool(
                abs(shift)>1.5*clocks.days and a['i1']>=.5*target['i1'] and a['i2']>=.5*target['i2']))
            time.append(a)
        for label in ['first','second','mean']:
            for check,values in [('field',[r[label]for r in trial[1:]]),
              ('time',[r[label]for r in time if r['field']==field and r['comparable']])]:
                observed=target[label]
                require(np.isfinite(observed),'target visit missing')
                v=np.asarray(values);v=v[np.isfinite(v)]
                require(len(v)>10,'insufficient comparisons')
                sums.append(dict(field=field,test=check,visit=label,target=observed,n=len(v),median=np.median(v),
                    robust=1.4826*np.median(abs(v-np.median(v))),high=v.max(),low=v.min(),
                    ge=int(np.sum(v>=observed)),inverse_ge=int(np.sum(-v>=observed)),
                    target_minus_median=observed-np.median(v)))
    return {'detector':pd.DataFrame(shots),'time':pd.DataFrame(time),'summary':pd.DataFrame(sums)}
def run(download=False,export=None):
    z=load()
    if download:exposure_check(*z)
    out=calculate(*z)
    for key,table in out.items():
        name='qlp_'+key+'.csv'
        if export is None:
            ref=pd.read_csv(HERE/'checks/phase'/name)
            pd.testing.assert_frame_equal(table,ref,atol=.003,rtol=1.e-6,check_exact=False,check_dtype=False)
        else:table.to_csv(export/name,index=False)
    print('Matched-filter checks on Sector 13. Fluxes in ppm. No independent-trial interpretation.')
    r=out['summary']
    print(r[r.visit=='mean'][['field','test','target','n','median','robust','high','low','ge','inverse_ge']].round(1).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify-archive',action='store_true',help='also refetch all available QLP comparisons over HTTPS')
    p.add_argument('--export',type=Path,help='store the test outputs instead of verifying')
    a=p.parse_args()
    run(a.verify_archive,a.export)
