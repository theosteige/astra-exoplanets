#!/usr/bin/env python3
"""Rerun discovery, holdout prediction, alternate fit and probability audit.

A four-sector search, including both signs, runs in a new temp directory.
No search output is ever loaded from the source checkout. The separate
prediction replay uses the archived *training-only* posterior sample.
"""
from pathlib import Path
import argparse,os,hashlib,io,shutil,tempfile
from types import SimpleNamespace
for variable in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[variable]="1"
import numpy as np,pandas as pd
from scipy.optimize import least_squares
from scipy.special import logsumexp
from audit import require, verify
import search as s
import measure as m

ROOT=Path(__file__).resolve().parent
def checksums():
    file=ROOT/'SHA256SUMS'
    seen=set()
    for line in file.read_text().splitlines():
        expected,name=line.split('  ',1)
        require(name not in seen,'duplicate manifest entry')
        seen.add(name)
        path=(ROOT/name).resolve()
        require(path.is_relative_to(ROOT),"unsafe path in manifest")
        require(hashlib.sha256(path.read_bytes()).hexdigest()==expected,"checksum mismatch in "+name)
    required={'inputs/sources.json','inputs/pixels.npz','inputs/pretest_draws.npz',
              'validation/summary.csv','validation/branches.csv.gz','validation/nearby.csv','community/ExoFOP-summary.md',
              'inputs/joint.npz','reproduce.py','audit.py','checks/summary.csv'}
    require(required<=seen,'missing core manifest entries')
    print("Verified",len(seen),"file checksums.")

def download():
    from archive_http import archive_session
    session=archive_session()
    from astropy.io import fits
    for k,h in m.metadata.items():
        require(h['url'].startswith(('https://stpubdata.s3.amazonaws.com/tess/public/','https://archive.stsci.edu/hlsps/qlp/')),'unexpected archive host')
        r=session.get(h['url'],timeout=(20,150))
        r.raise_for_status()
        require(hashlib.sha256(r.content).hexdigest()==h['archive_sha256'],"archive file has changed, sector "+k)
        with fits.open(io.BytesIO(r.content),memmap=False) as a, np.load(m.A/h['file']) as z:
            require(a[0].header['SECTOR']==int(k) and int(a[0].header['TICID'])==m.T,'wrong object')
            for field in z.files:
                require(np.array_equal(a[1].data[field].astype(z[field].dtype),z[field],equal_nan=True),f'mismatch in {field} S{k}')
        print(f"Verified sector {k}, original FITS SHA-256 and all exported columns",flush=True)

def search():
    with tempfile.TemporaryDirectory() as d:
        s.HERE=Path(d)
        s.ROOT=s.HERE/'prep';s.ROOT.mkdir()
        s.WD=s.HERE/'wide';s.WD.mkdir()
        shutil.copyfile(ROOT/'sparsegrid.cpp',s.HERE/'sparsegrid.cpp')
        products={}
        for sector in [27,67,92,94]:
            with np.load(m.A/f's{sector:04d}.npz')as h:products[sector]=dict(h)
        z,meta,tau=s.prepare(m.T,.729818,np.nan,products=products)
        require(len(meta)==4 and np.isclose(tau,.06128179943752416),'bad search input')
        np.savez(s.ROOT/f'{m.T}.npz',**z,tau1=tau)
        s.screen(m.T)
        with np.load(s.WD/f'{m.T}.npz') as h: peaks=h['H']
    # The recurrence subset is a post-selection way to identify the
    # published row. It is not a predetermined survey significance cut.
    hits=peaks[(peaks[:,9]>=6)&(peaks[:,10]>=4)]
    dips=hits[hits[:,17]==1]
    require(len(dips)>0,"no recovery")
    best=dips[np.argmax(dips[:,7])]
    p=best[3]/s.BINS;e=best[0]/s.BINS
    print(f"{len(peaks)} retained templates, {len(dips)} repeated dips, {len(hits)-len(dips)} repeated brightenings")
    print(f"Recovered P={p:.9f} d, anchor BTJD={e:.6f}, ranking score={best[7]:.6f}")
    require(abs(p-14.24507168459)<1.e-7 and abs(e-2044.15)<1.e-6 and abs(best[7]-9.51778)<.0001,"search mismatch")
    return p,e

def independent(period,anchor):
    """A separate uncorrelated fit. Start from the box-search peak alone.

    Exclude both known signals using published clocks. At every iteration
    fit independent intercepts and slopes in each new-transit window.
    This fit is a check and does not replace the full joint posterior.
    """
    def observations(sectors):
        vis=[]
        for sector in sectors:
            v=m.lc(m.T,sector)
            for cycle in m.cycles(v,period,anchor,.15):
                center=anchor+cycle*period
                dist=v.t-center
                take=v.ok&(abs(dist)<.37)
                for pp,ee,hw in [(5.7772122377363,2040.86632,2.56341),(2.216142,3803.2097,1.58)]:
                    take &= abs(s.delta(v.t,pp,ee))>.84*hw/24.
                t=dist[take];y=v.y[take]
                if len(t)<11 or sum(abs(t)<.08)<2: continue
                f=(y/np.median(y)-1.)*1.e6
                noise=max(100.,s.mad(np.diff(f))/np.sqrt(2.))
                X=np.column_stack([np.ones(len(t)),t])
                Q,_=np.linalg.qr(X)
                vis.append((cycle,t,f,noise,Q,v.dt))
        return vis
    def residual(params,vis):
        dt,dp,k,b,h=params
        z=[]
        for i,t,f,noise,Q,exposure in vis:
            model=m.transit(t-(dt+i*dp)*.001,period+dp*.001,k,b,h/24.,.458,.184,exp=exposure,n=11)
            diff=f-model
            z.append((diff-Q@(Q.T@diff))/noise)
        return np.concatenate(z)
    x=[0.,0.,.033,.47,3.4]
    bounds=([-50.,-.5,.01,.001,1.6],[50.,.5,.08,.98,5.5])
    train=observations([27,67,92,94])
    require(len(train)==7,'discovery count')
    for label,vis in [('4-sector fit',train),('5-sector fit',train+observations([13]))]:
        fit=least_squares(residual,x,args=(vis,),bounds=bounds,loss='soft_l1',f_scale=2.,x_scale='jac')
        require(fit.success,'independent fit did not converge')
        dt,dp,k,b,h=fit.x
        p=period+dp*.001
        print(f"{label}   P={p:.8f} d, epoch={anchor+dt*.001:.6f}, k={k:.5f}, duration={h:.3f} h")
        require(abs(p-14.245168)<.0003 and .020<k<.045 and 2.5<h<4.2,'independent fit inconsistent')

def depths():
    ref=pd.read_csv(ROOT/'checks/depths.csv')
    ref=ref[(ref.deg==1)&(ref['how']=='sub')&(ref.width==3)]
    for src in ['pdc','sap']:
        data=[(w,m.getcurve(w))for w in m.allvis(src)]
        require(len(data)==9,'expected nine windows')
        for label,select in [('pred',lambda w:w.s==13),('disc',lambda w:w.s!=13),('all',lambda w:True),
            ('clean',lambda w:w.cy not in [-27,128]),('odd',lambda w:w.cy%2==1),('even',lambda w:w.cy%2==0)]:
            z=m.joint([g for w,g in data if select(w)],m.body(0).depth)
            expected=ref[(ref.tag==label)&(ref.source==src)].iloc[0]
            for k in ['joint_dep','joint_se','n']:
                require(abs(z[k]-expected[k])<.001,'depth mismatch '+str((src,label,k,z[k],expected[k])))
            if label in ['pred','disc','all','clean']:
                print(f"{src} {label:6s}   n={z['n']}   {z['joint_dep']:.1f} ± {z['joint_se']:.1f} ppm")

def holdout():
    ref=pd.read_csv(ROOT/'checks/predictions.csv')
    with np.load(m.A/'pretest_draws.npz') as a:
        draws=[[SimpleNamespace(**dict(zip(a['fields'],v)))for v in a[str(j)]]for j in range(3)]
    # The two earlier events share each draw. Average over possible clocks
    # only after summing the likelihoods of the two visits at that draw.
    for src in ['sap','pdc']:
        byvisit=[]
        for cy in [-27,-26]:
            w=m.region(13,cy,src,how='raw')
            def predict(q,trial):
                x=w.t-(q.epoch+q.period*cy) if trial else s.delta(w.t,q.period,q.epoch)
                if np.min(abs(x))>q.days:return np.zeros_like(x)
                return m.template(q,x,w.dt)*q.depth
            new,cat,short=[np.array([predict(q,j==0) for q in samples])for j,samples in enumerate(draws)]
            null=w.y[:,None]+(cat+short).T
            both=null+new.T
            def score(r):
                rows=[]
                for amp,rho in m.grid():
                    c,f=m.projector(w.x,w.X,w.err,amp,rho)
                    rows.append(c-.5*np.sum(f(r)**2,axis=0))
                return logsumexp(rows,axis=0)
            pair=np.vstack([score(null),score(both)])
            byvisit.append(pair)
        for cy,z in zip([-27,-26,999],byvisit+[sum(byvisit)]):
            ll=logsumexp(z,axis=1)
            want=ref[(ref.cy==cy)&(ref.source==src)&(ref.deg==1)].gain.iloc[0]
            require(abs((ll[1]-ll[0])-want)<1.e-5,'held-out likelihood mismatch')
            print(f"S13 {src} {str(cy) if cy!=999 else 'joint'}   predictive ΔlnL={ll[1]-ll[0]:.5f}")
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify-download',action='store_true',help='also verify all five original MAST products')
    p.add_argument('--skip-compiler',action='store_true',help='omit search and alternate fit if no C++ compiler is installed')
    p.add_argument('--verify-pixels',action='store_true',help='also verify the archive TPFs and TESSCut fluxes in memory')
    p.add_argument('--full',action='store_true',help='recompute all retained log densities, control phases and velocity limits')
    args=p.parse_args()
    if args.skip_compiler and args.full:
        p.error('--full requires a C++ compiler and cannot be combined with --skip-compiler')
    checksums()
    if args.verify_download:download()
    if not args.skip_compiler:independent(*search())
    depths()
    holdout()
    from localize import localize
    localize(check=args.verify_pixels)
    from aperture import check
    check()
    verify()
    import nearby
    nearby.run()
    from community.check_drafts import run as drafts
    drafts()
    if args.full:
        import neighbors,dwarfs,controls,external
        external.run()
        controls.run()
        neighbors.run()
        dwarfs.run()
        import fit, velocity
        with tempfile.TemporaryDirectory() as d:
            fit.f.setup(d)
            h=fit.f.Fold()
            import forecast
            forecast.run(fit.replay(h,True))
            fit.phase_test()
            velocity.limits(h)
            import binary
            binary.run()
    print("Reproduction checks passed. A matching signal alone cannot establish a planet.")
if __name__=='__main__':main()
