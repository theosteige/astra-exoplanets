"""Remeasure differential zs fluxes and stress the nearby reference star.

Use two bright stars separated by 62.61 arcsec as a common PSF pair.
The faint companion to the second bright star is nearly at the offset
of the northern source from the first bright star. It enters negatively.
No positivity constraints or priors. See the note for interpretation.
"""
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[k]="1"
import argparse,itertools,json
from pathlib import Path
import numpy as np
import pandas as pd
from halo import NS, paired, moment
from audit import HERE, require

def frames():
    with np.load(HERE/'inputs/zs_pairs.npz')as z: ims=z['images']
    h=json.loads((HERE/'inputs/zs_frames.json').read_text())
    require(ims.shape==(25,2,39,39) and len(h)==25,'frame count')
    for m,(p,q) in zip(h,ims):
        a,b=m['centers']
        xx=np.zeros((123,2))
        xx[1],xx[2],xx[122]=m['se'],m['north'],m['other']
        # Camera solution predicts the difference of the two absolute centers.
        # Replace its local scale and rotation using centroids measured in this pair.
        ma=np.asarray(moment(p,*a)[:2])-a
        mb=np.asarray(moment(q,*b)[:2])-b
        ratio=1.+complex(*(mb-ma))/complex(*m['reference'])
        transform=np.array([[ratio.real,ratio.imag],[-ratio.imag,ratio.real]])
        yield NS(image=p.astype(float),pos=a,xy=xx,h=m),NS(image=q.astype(float),pos=b,xy=xx,h=m),transform

def block(design,y):
    # Sum normal equations with common relative intensities, varying PSF per image.
    g=np.column_stack([*design,y])
    return g.T@g

def report(matrix):
    S=matrix[:3,:3]
    t=matrix[:3,3]
    cov=np.linalg.inv(S)
    a=cov@t
    # Nulling or fixing reference neighbor flux is a diagnostic only.
    zero=np.linalg.solve(S[:2,:2],t[:2])
    slope=-np.linalg.solve(S[:2,:2],S[:2,2])[1]
    return dict(se=a[0],north=a[1],other=a[2],formal=np.sqrt(cov[1,1]),
                correlation=cov[1,2]/np.sqrt(cov[1,1]*cov[2,2]),
                north_at_zero=zero[1],slope=slope,ref_for_1704=(1704.-zero[1])/slope)

def test():
    archived=pd.read_csv(HERE/'checks/lco/diff.csv')
    archived=archived[archived.include=='both'].set_index(['id','mode','source'])
    parts=list(frames())
    cameras=np.array([a.h['inst']for a,b,t in parts])
    answer=[];angles=[];grid=[];cal=[]
    for degree in [1,2,3]:
        nominal=[];adjusted=[];shifts=[];rotated=[]
        # Coherent detector offsets applied to a source across frames.
        # The two northern offsets can vary independently of each other.
        delta=[(0.,0.)]+[(i,j)for r in (.1,.2) for i,j in itertools.product((-r,0.,r),repeat=2) if i or j]
        offsets=np.asarray(delta)
        for a,b,T in parts:
            o=paired(a,b,degree)
            expected=[archived.loc[(a.h['id'],degree,j),'flux']for j in (1,2,122)]
            np.testing.assert_allclose(o.val,expected,rtol=1.e-6,atol=.002)
            nominal.append(block(o.W.T,o.v))
            xy=np.vstack([o.xy,o.ref])
            loc=xy@T
            if degree==2:
                cal.append(dict(id=a.h['id'],camera=a.h['inst'],max_change=np.linalg.norm(loc-xy,axis=1).max(),
                                gap=np.linalg.norm(loc[1]-loc[2])))
            def col(i,x):
                return -o.blob(*x,True) if i==2 else o.blob(*x)
            base=col(0,loc[0])
            cols=[np.stack([col(i,loc[i]+d)for d in offsets])for i in (1,2)]
            # Reuse all overlaps to keep the two-dimensional grid inexpensive.
            G=np.vstack([base,*cols,o.v])
            M=G@G.T
            selector=np.array([[0,1+i,1+len(delta)+j,len(G)-1]
                               for i in range(len(delta))for j in range(len(delta))])
            boxes=M[selector[:,:,None],selector[:,None,:]]
            shifts.append(boxes); adjusted.append(boxes[0])
            ring=[]
            for angle in np.arange(0,360,5):
                r=np.radians(angle)
                rel=loc@np.array([[np.cos(r),np.sin(r)],[-np.sin(r),np.cos(r)]])
                if np.linalg.norm(rel[:,None]-loc[None,:],axis=2).min()<3.5:
                    ring.append(np.full((4,4),np.nan))
                    continue
                # Project true sky companions out of the data AND control columns.
                C=np.column_stack([col(i,x)for i,x in enumerate(rel)])
                C-=o.W@(o.cov@(o.W.T@C))
                ring.append(block(C.T,o.fitres))
            rotated.append(ring)
        for label,data in [('catalog',nominal),('adjusted',adjusted)]:
            for exclude in ['none',*np.unique(cameras)]:
                use=(cameras!=exclude)
                answer.append(dict(mode=degree,geometry=label,omit=exclude,n=int(use.sum()),
                                   **report(np.sum(np.array(data)[use],axis=0))))
        for (d1,d2),mat in zip(itertools.product(delta,repeat=2),np.sum(shifts,axis=0)):
            grid.append(dict(mode=degree,dx=d1[0],dy=d1[1],ref_dx=d2[0],ref_dy=d2[1],
                             limit=max(map(abs,d1+d2)),**report(mat)))
        for angle,mat in zip(range(0,360,5),np.sum(rotated,axis=0)):
            if np.isfinite(mat).all():angles.append(dict(mode=degree,deg=angle,**report(mat)))
        print('Finished angular order',degree,flush=True)
    return {k:pd.DataFrame(v)for k,v in dict(joint=answer,rotated=angles,offsets=grid,astrometry=cal).items()}

def run(out=None):
    tables=test()
    for k,a in tables.items():
        name='zs_'+k+'.csv'
        if out is None:
            b=pd.read_csv(HERE/'checks/lco'/name,keep_default_na=False)
            pd.testing.assert_frame_equal(a,b,rtol=1.e-5,atol=.004,check_dtype=False,check_exact=False)
        else:
            a.to_csv(out/name,index=False)
    print('Largest empirical offset correction in pixels',tables['astrometry'].max_change.max())
    z=tables['joint']
    print(z[z.omit=='none'].round(3).to_string(index=False))
    print('Leave-one-camera range, all orders')
    print(z[z.omit!='none'].groupby('mode').north.agg(['min','max']).round(1))
    print('Flux ranges across perturbations')
    print(tables['offsets'].groupby(['mode','limit']).north.agg(['min','max']).round(1))
    print('Rotated controls, ppm')
    print(tables['rotated'].groupby('mode').north.agg(['count','min','max','std']).round(1))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--export',type=Path,help='write tables instead of comparing with the reference')
    run(p.parse_args().export)
