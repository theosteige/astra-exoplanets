"""Retrospective 2006/09 chromatic displacement checks using the 2017.5 Gaia fit.

Uses the entire two-coordinate response from real stamp perturbations and a
common orbit. No direct-image contrast term from those stamps enters the odds.
This quantifies what the older images add under explicit assumptions. It is
not a calibrated probability of planetary status.
"""
import numpy as np
import pandas as pd
from functools import lru_cache
from scipy.interpolate import RegularGridInterpolator
from scipy.linalg import block_diag
from unittest.mock import patch
import json,sys,time
import epic211_agegrid as ages
from epic211_agegrid import nw,eg,ts,t,fl
from epic211_neowise import af
import epic211_early_plate as base
import epic211_host_sensitivity as hs
B=base.B
BS=base.BANDS
def save(name,df):
    t.table('../early_plate/'+name,df)

@lru_cache(None)
def setup():
    plate=json.loads((B/'plate.json').read_bytes())
    assert plate['inputs']==base.inputs()[-1] and plate['target']==nw.TARGET
    a=[plate['solutions'][b]for b in BS]
    ctrl=pd.read_csv(B/'matched_controls.csv',index_col=0)
    assert len(ctrl)==28 and nw.TARGET not in ctrl.index
    assert list(ctrl.columns)==[b+'_'+e for b in BS for e in ['e','n']]
    P=ctrl.corr().to_numpy()
    # Retain all within-image terms. Rescale common-control cross-correlations
    # to the actual covariance in each target prediction. Half-shrink toward
    # a block diagonal and retain the raw and single-image calculations too.
    def covariances(tag):
        blocks=[np.asarray(v[tag]) for v in a]
        E=block_diag(*blocks)
        M=block_diag(*[np.linalg.cholesky(b)@np.linalg.inv(np.linalg.cholesky(P[j:j+2,j:j+2]))
            for j,b in zip([0,2,4],blocks)])
        C=M@P@M.T
        for j in (0,2,4):np.testing.assert_allclose(C[j:j+2,j:j+2],E[j:j+2,j:j+2])
        assert np.linalg.eigvalsh(C).min()>0.
        return C,(C+E)/2.,E
    raw,mid,diag=covariances('cov')
    _,boot,_=covariances('boot')
    # Precompute the linear projection of the fitted AL displacement at
    # each external exposure. A linear proper motion alone is insufficient
    # if Gaia fits, e.g., a perturbation at almost one year as parallax.
    dates,ss,cc,ops=t.astrometry()
    tr=pd.read_csv(t.AST)
    gd=dates[:-1]
    sig,_,r,_=ops['p90']
    A=np.column_stack([ss,cc,tr.pf_al,gd*ss,gd*cc,-tr.cf_al])
    op=np.linalg.pinv(A/sig[:,None])/sig
    epochs=np.array([d['epoch']-t.EPOCH for d in a])
    Z=np.array([q for d,dt in zip(a,epochs)
        for q in [[1.,0.,d['pf'][0],dt,0.,0.],[0.,1.,d['pf'][1],0.,dt,0.]]])
    H=Z@op
    np.testing.assert_allclose(H@A,Z,atol=1.e-11)
    np.testing.assert_allclose(H@(sig*r),0.,atol=1.e-10)
    G=(H*sig)@(H*sig).T
    gv=nw.calibration()
    X=(H*sig)@(gv['op']*sig).T
    assert np.sqrt(np.diag(G)).max()<1.5
    assert np.max(abs(X)/np.sqrt(np.outer(np.diag(mid),np.diag(gv['cov']))))<.02
    return dict(dates=gd,epochs=epochs,h=ss,j=cc,H=H,U=ctrl.to_numpy(),
        target=np.concatenate([np.array(d['value']) for d in a]),
        raw=raw,mid=mid,diag=diag,boot=boot,G=G,X=X,sd=np.sqrt(np.diag(G)),
        dof=min(d['dof'] for d in a))

@lru_cache(None)
def response(b):
    g=pd.read_csv(B/('gain_'+b+'.csv.gz'))
    n=g.source_id.unique()
    assert len(n)==2 and len(g)==9840
    rd,dm,angles=base.RAD,base.DMS,base.ANGLES
    parts=[]
    for sid in n:
        for sign in [1,-1]:
            a=g[(g.source_id==sid)&(g.sign==sign)].sort_values(['sep','pa','dm'])
            b0=a[a.sep==0].sort_values('dm')
            b1=a[a.sep>0]
            assert len(b0)==len(dm)
            assert not b1.duplicated(['sep','pa','dm']).any()
            coords=np.stack(np.meshgrid(rd[1:],angles,dm,indexing='ij'),axis=-1)
            np.testing.assert_allclose(b1[['sep','pa','dm']].to_numpy(),coords.reshape(-1,3))
            def convert(x):
                # Interpolate the displacement per unit photocenter fraction.
                # For a negative injection invert the ideal negative fraction.
                return (1+sign*10.**(.4*x.dm.to_numpy()))[:,None]*x[['x','y']].to_numpy()
            u=convert(b1).reshape(*coords.shape[:3],2)
            v=np.repeat(convert(b0)[None,None],len(angles),axis=1)
            w=np.concatenate([v,u],axis=0)
            parts.append(np.concatenate([w,w[:,0:1]],axis=1))
    return RegularGridInterpolator((rd,np.r_[angles,360.],dm),np.stack(parts,axis=-2),
               bounds_error=True)

def interpolate(b,x,y,mag):
    sep=np.hypot(x,y)/1.e3
    pa=np.degrees(np.arctan2(x,y))%360.
    active=(sep<=base.RAD[-1])&(mag>=base.DMS[0])&(mag<=base.DMS[-1])
    data=np.zeros((len(x),4,2))
    data[active]=response(b)(np.column_stack([sep,pa,mag])[active])/(1.+10.**(.4*mag[active,None,None]))
    return data,active

def magnitudes(pop,law):
    data=af.colors.calibration()
    age,k=af.colors.LAWS[law]
    x=data[data.age_gyr==age].sort_values('mass_msun')
    m=pop.m2.to_numpy()
    assert x.mass_msun.min()<=m.min()<=m.max()<=x.mass_msun.max()
    def flux(b):return np.interp(m,x.mass_msun,x['d'+b+'_'+k])
    K,J,I=map(flux,('Ks','J','Ic'))
    assert np.max(abs(pop.dk.to_numpy()-K))<1.e-6
    # No exact Z band synthesis. Only test the bracket in sensitivity runs.
    return K,J,I

def solve(pop,law):
    c=setup()
    x,y=af.mo.xy(pop,c['epochs'])
    gx,gy=af.mo.xy(pop,c['dates'])
    along=gx*c['h']+gy*c['j']
    across=gx*c['j']-gy*c['h']
    gflux=10.**(-.4*pop.dg.to_numpy())[:,None]
    mu=(pop.q.to_numpy()/(1.+pop.q.to_numpy()))[:,None]
    def predict(F):
        return (((F/(1.+F)-mu)*along)@c['H'].T)+np.stack([x*mu,y*mu],axis=-1).reshape(len(pop),6)
    gaia=predict(gflux*np.exp(-.5*((along/140.)**2+(across/350.)**2)))
    K,J,I=magnitudes(pop,law)
    def pull(i,dm):return interpolate(BS[i],x[:,i],y[:,i],dm)
    k,ok1=pull(0,K)
    j,ok2=pull(1,J)
    zi,ok3=pull(2,I)
    zj,ok4=pull(2,J)
    return c,dict(k=k,j=j,zi=zi,zj=zj),[gaia,predict(gflux),predict(0.)],(ok1,ok2,ok3,ok4)

def likelihood(c,d,active,key,over=1.,both=False):
    n=d.shape[-1]
    assert n in [2,4,6]
    # One joint heavy-tailed residual for the included axes. The covariance
    # from common control stars includes their propagation uncertainties.
    Q=np.linalg.inv(c[key][:n,:n]*over**2)
    u=c['target'][:n];r=u@Q@u
    y=d@Q
    penalty=(d*y).sum(axis=-1)
    h=2*y@u
    delta=penalty-(abs(h) if both else h)
    out=(1.+delta/(c['dof']+r))**(-.5*(c['dof']+1.))
    return np.where(active,out,1.)

def multipliers(pop,law):
    c,v,go,(k,j,zi,zj)=solve(pop,law)
    def mean(a):return (a[:,0]+a[:,2])/2.
    K=mean(v['k'])
    KJ=np.column_stack([K,mean(v['j'])])
    a=KJ-go[0][:,:4]
    z=dict(k=likelihood(c,K-go[0][:,:2],k,'mid'),kj=likelihood(c,a,k&j,'mid'),
        corr=likelihood(c,a,k&j,'raw'),boot=likelihood(c,a,k&j,'boot'),
        separate=likelihood(c,a,k&j,'diag'))
    for key,active in [('zi',zi),('zj',zj)]:
        z[key]=likelihood(c,np.column_stack([KJ,mean(v[key])])-go[0],k&j&active,'mid')
    raw=np.concatenate([v['k'],v['j']],axis=2)
    for i,key in enumerate(['star1','reverse1','star2','reverse2']):
        z[key]=likelihood(c,raw[:,i]-go[0][:,:4],k&j,'mid')
    # Stress with the least informative of all centroid response templates,
    # G-absorption cases, reflected sky direction, and enlarged uncertainties.
    z['adverse']=np.maximum.reduce([likelihood(c,.8*raw-g[:,None,:4],
            (k&j)[:,None],'boot',1.25,True).max(axis=1)for g in go])
    return z,k&j

def measure(pop,law):
    b,meta=nw.measure(pop,law)
    z,ok=multipliers(pop,law)
    d={'reference':b['fixed'],'weak_ref':b['weak'],'relaxed_ref':b['relaxed']}
    for key,f in z.items():
        assert np.isfinite(f).all()and(f>0.).all()
        d[key]=b['fixed']*f
    d.update(weak=b['weak']*z['adverse'],relaxed=b['relaxed']*z['adverse'],
        weak_kj=b['weak']*z['kj'],relaxed_kj=b['relaxed']*z['kj'],
        missing=b['fixed']*(~ok),mixed=b['fixed']*(.5+.5*z['kj']))
    return d,meta


def simulate(law):
    checks=pd.read_csv((ages.D if law in ages.MORE else nw.D)/(law+'_weight.csv.gz'))
    r=[];d=[]
    for seed in eg.SEEDS:
        now=time.monotonic()
        with patch.object(eg,'measures',lambda p:measure(p,law)):
            val,info=eg.runset(law,seed,eg.NEXP)
        a=checks.loc[checks.seed==seed].set_index('model')
        for k,orig in [('reference','fixed'),('weak_ref','weak'),('relaxed_ref','relaxed')]:
            cols=[f'm{j:02d}'for j in range(40)]
            np.testing.assert_allclose(val.loc[val.model==k,cols].values[0],
                a.loc[orig,cols].to_numpy(float),atol=1.e-14,rtol=1.e-10)
        r.append(val);d.append(info)
        print(law,seed,'input and reference ok',round(time.monotonic()-now,2),flush=True)
    for label,x in [('weight',r),('info',d)]:
        save(law+'_'+label+'.csv.gz',pd.concat(x,ignore_index=True))

def combine():
    rows=[]
    pixels=ts.models()
    for law in ages.ALL:
        a=pd.read_csv(B/(law+'_weight.csv.gz'))
        assert set(a.seed)==set(eg.SEEDS) and not a.duplicated(['seed','model']).any()
        z=[{key:v.filter(regex='^m[0-9]+$').to_numpy(float)for key,v in b.set_index('model').iterrows()}
              for seed,b in a.groupby('seed')]
        fl.odds.spectra.cache_clear()
        rows.extend(fl.summarize(law,z))
        with patch.object(fl.odds,'grids',ts.pix.pixel_grids),patch.object(fl.odds,'reference',lambda:pixels):
            fl.odds.spectra.cache_clear()
            rows.extend(fl.summarize(law,z))
        fl.odds.spectra.cache_clear()
    scores=pd.DataFrame(rows)
    keys=['law','pipeline','metric','population']
    assert not scores.duplicated(keys).any()
    old=pd.read_csv(ages.D/'scores.csv.gz')
    how={'reference':'fixed','weak_ref':'weak','relaxed_ref':'relaxed'}
    ref=scores[scores.metric.isin(how)].copy()
    ref.metric=ref.metric.map(how)
    ref1=old[old.metric.isin(how.values())].copy()
    pd.testing.assert_frame_equal(ref1.set_index(keys).sort_index(),ref.set_index(keys).sort_index(),
            check_dtype=False,atol=2.e-13,rtol=1.e-9)
    save('scores.csv.gz',scores)
    print('checked overlaps',len(ref1),flush=True)
    p=hs.check_age()
    z=pd.read_csv(hs.OUT/'binary_and_field.csv')
    c=hs.coeval(scores,p)
    merged=hs.combine(c,z[z.config=='paired'])
    assert (merged.groupby(['age','population','metric']).size()==17).all()
    save('grid.csv.gz',merged)
    screen=c[(c.metric.isin(['kj','k','boot','adverse','weak','relaxed']))&
        (c.population.isin(['original','central','wide_bd']))&c.age.isin(['E1_flat','E2_flat','E2_log','a5','a1'])]
    save('stress.csv.gz',hs.combine(screen,z))
    view=merged[(merged.pipeline=='horne-flat')&(merged.population=='original')&
            merged.age.isin(['E1_flat','E2_flat','E2_log','a1','a5'])]
    print((view.pivot(index='metric',columns='age',values='fraction')*100).round(4).to_string())

if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='simulate':
        for law in sys.argv[2:]or ages.ALL:simulate(law)
    elif sys.argv[1]=='combine':combine()
    else: raise ValueError(sys.argv)

