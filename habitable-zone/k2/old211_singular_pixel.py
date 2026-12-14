"""Adversarial C16 single-pixel and exposure omissions in the 75.665 d hypothesis.

Use only already-inspected K2 pixel products. Refit each pixel's timestamp
weights separately and propagate cross-pixel covariance on the shared rows.
The explicit omission of cadence 156263 at (3,4) is post hoc. A sign-symmetric
family applies the same residual-based rule to every event and control.
"""
from copy import copy
import numpy as np
import pandas as pd
from astropy.io import fits

from old211_pixels import (targets, make, OUTER, setup, E, P, D, G, regression,
                           subset, shape, RESET, joined)
from prf_211904757 import calibrate, window
from injections_211904757 import lin

CELL = (156263,3,4)


def prepare(a, center, p):
    r = regression(a, center, [E,P,D,G])
    base = window(a, r, center, [center,1.e5,*p[1:]], 1, 0.)
    base.j = -1
    k = np.searchsorted(r.cadence,base.tag)
    assert np.array_equal(r.cadence[k],base.tag)
    return base,r,k


def estimate(info, mode, insert=0., extra=0.):
    base,r,k = info
    z=copy(base)
    a=z.cam
    x=z.rel / .16
    h=z.h
    model=r.model[k]
    residual=r.res[k] - (insert*1.e-6*h)[:,None]*model
    pix=np.flatnonzero((a.grid[:,0]==3)&(a.grid[:,1]==4))
    closest=np.argmin(abs(z.rel))
    if extra!=0.:
        assert a.c==16 and len(pix)==1
        residual[closest,pix[0]]+=extra
    # Independent linear line and transit coefficient per pixel when checking
    # isolated excursions. Neither sign nor overall source position is assumed.
    X=np.column_stack([np.ones(len(x)),x,h])
    hat=X@np.linalg.pinv(X)
    scaled=(residual-hat@residual)/np.sqrt(np.maximum(1.-np.diag(hat),1.e-10)[:,None]*np.diag(r.cov))
    keep=np.ones_like(scaled,dtype=bool)
    if mode=="single" and a.c==16:
        keep[z.tag==CELL[0],pix[0]]=False
    if mode=="cadence" and a.c==16:
        keep[z.tag==CELL[0]]=False
    if mode=="pixel_series" and a.c==16:
        # Equivalent to giving this element of the final difference image
        # effectively infinite variance while leaving its reference flux intact.
        pass
    if mode.startswith("clip"):
        cutoff=float(mode.split("_")[-1])
        keep=abs(scaled)<cutoff
    if mode=="synthetic_cell" and a.c==16:
        keep[closest,pix[0]]=False
    w=np.tile(z.cw[:,None],(1,len(a.grid)))
    for j in np.flatnonzero(~keep.all(axis=0)):
        use=keep[:,j]
        Q=X[use]
        if len(Q)<4 or np.linalg.matrix_rank(Q)<3:
            raise ValueError('too few usable rows for the aperture contrast')
        w[:,j]=0.
        w[use,j]=np.linalg.pinv(Q)[2]
    # Each retained pixel fits its line and depth on exactly its own support.
    assert np.max(abs(X.T@w-np.array([[0.],[0.],[1.]])))<1.e-8
    z.delta=-(w*residual).sum(0)
    z.ref=((w*h[:,None])*model).sum(0)
    z.tot=z.ref.sum()
    z.C=(w.T@w)*r.cov
    if mode=='pixel_series' and a.c==16:
        z.C[pix[0],pix[0]]+=np.max(np.diag(z.C))*1.e9
    if mode=='base' and insert==0. and extra==0.:
        assert np.allclose(base.delta,z.delta) and np.allclose(base.C,z.C)
    calibrate(z)
    rows=[]
    for i,j in zip(*np.where(~keep)):
        rows.append(dict(mode=mode,campaign=a.c,cadence=z.tag[i],tc_bkjd=z.tc,
                         col=a.grid[j,0],row=a.grid[j,1],mission=a.ap['pipeline'][j],
                         residual=residual[i,j],studentized=scaled[i,j],profile=h[i],
                         original_weight=z.cw[i]))
    return z,rows,scaled


def telemetry(a,info):
    base,r,k=info
    idx=np.flatnonzero((a.grid[:,0]==3)&(a.grid[:,1]==4))[0]
    _,_,scores=estimate(info,'base')
    rows=[]
    with fits.open('archive/combined/211904757/tpf_16.fits.gz',memmap=False) as data:
        block=data[1].data
        cas=np.asarray(block['CADENCENO'])
        for i in range(len(k)):
            no=int(base.tag[i])
            item=block[np.flatnonzero(cas==no)[0]]
            fields={key:float(item[key][4,3]) for key in ('RAW_CNTS','FLUX','FLUX_ERR','FLUX_BKG','FLUX_BKG_ERR','COSMIC_RAYS') if key in block.names}
            rows.append(dict(cadence=no,bkjd=r.t[k[i]],quality=int(item['QUALITY']),
                             x=float(item['POS_CORR1']),y=float(item['POS_CORR2']),
                             profile=base.h[i],weight=base.cw[i],prediction=r.model[k[i],idx],
                             residual=r.res[k[i],idx],sigma=np.sqrt(r.cov[idx,idx]),
                             detrended_z=scores[i,idx],**fields))
    pd.DataFrame(rows).to_csv(OUTER/'pixel_3_4.csv',index=False)


def direct(windows,profiles):
    results=[]
    omitted=[]
    for mode in ('base','single','cadence','pixel_series','clip_5','clip_6','clip_8','clip_12','clip_16'):
        series=[]
        for c,info in windows.items():
            try:
                z,flags,scores=estimate(info,mode)
            except ValueError as err:
                print('No support:',c,mode,str(err),flush=True)
                break
            omitted.extend(flags)
            series.append(z)
            results.append(dict(mode=mode,campaign=c,ncells=len(flags),**joined([z])))
        if len(series)==3:
            results.append(dict(mode=mode,campaign=0,ncells=sum(row['mode']==mode for row in omitted),**joined(series)))
    table=pd.DataFrame(results)
    table.to_csv(OUTER/'pixel_omissions.csv',index=False)
    pd.DataFrame(omitted).to_csv(OUTER/'pixel_rejections.csv',index=False)
    print(table[table.campaign.isin([16,0])][['mode','campaign','ncells','estimate','z','grid_east','grid_north','grid_r','grid_target_delta']].round(3).to_string(index=False),flush=True)
    return table


def main():
    setup()
    basis={c:make(c)for c in (5,16,18)}
    p=targets()
    windows={c:prepare(a,p[c][0],p[c]) for c,a in basis.items()}
    telemetry(basis[16],windows[16])
    direct(windows,p)


if __name__=='__main__':
    main()
