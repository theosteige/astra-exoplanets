"""Empirical scale test for the retrospective UKIDSS position comparison.

Use stars as the independent units. Project both signs onto measured offsets.
No pixel, spectrum or transit retrieval. This is a static power stress only.
"""
import numpy as np
import pandas as pd
from scipy.stats import f
import epic211_old_motion as old
from epic211_old_motion import B,base

def trial(c,n):
    u=c['U'][:,:n]
    target=c['target'][:n]
    rows=[]
    # Do not register the 28 residuals as 28 new blind test objects. Some
    # were used in selecting the original plate and in estimating dispersion.
    for key in ['mid','diag','raw','boot']:
        A=c[key][:n,:n]
        Q=np.linalg.inv(A)
        d=np.einsum('ij,ij->i',u@Q,u)
        s=target@Q@target
        rows.append(dict(dimension=n,scale=key,N=len(u),q_target=s,q_med=np.median(d),
            q_max=d.max(),rank_p=(1+(d>=s).sum())/(1+len(u)),scale2=np.mean(d)/n,
            inside_95=int((d<=n*c['dof']/(c['dof']+1-n)*f.ppf(.95,n,c['dof']+1-n)).sum())))
    return rows

def input_grid():
    mass=[.074,.075,.076,.078,.080,.085,.090,.095,.10,.11,.12]
    sep=[.1,.15,.2,.25,.3,.35,.4,.5,.6,.7,.8,.9,.99]
    # For this diagnostic keep the displacement constant over the interval,
    # approximating Gaia as an unresolved G flux centroid. The main orbit
    # calculation propagates the centroid motion separately.
    z=old.af.colors.calibration().query('age_gyr==5').sort_values('mass_msun')
    def val(m,p):
        return np.interp(m,z.mass_msun,z['d'+p+'_nom'])
    phi=np.deg2rad(np.arange(0.,360.,15.))
    unit=np.stack([np.sin(phi),np.cos(phi)],axis=1)
    for m in mass:
        g,k,j=(val(m,b)for b in ['G','Ks','J'])
        for r in sep:
            v=r*1000.*unit
            gw=v/(1.+10.**(.4*g))
            def pull(b,dm):
                y,ok=old.interpolate(b,*v.T,np.full(len(v),dm))
                assert ok.all()
                return y[:,::2].mean(axis=1)-gw
            yield dict(mass=m,sep=r,dG=g,dK=k,dJ=j),np.column_stack([pull('K06',k),pull('J09',j)])


def power(c):
    rows=[]
    for n in (2,4):
        u=c['U'][:,:n]
        Q=np.linalg.inv(c['mid'][:n,:n])
        norm=lambda y:np.sqrt(np.einsum('...i,...i->...',y@Q,y))
        # Exact finite ranks attainable in 28 stars. Threshold is the
        # second highest residual among the other 27 stars for each trial.
        d0=norm(u)
        q=np.array([np.sort(np.delete(d0,i))[-2]for i in range(len(u))])
        assert sum(d0>q)==2
        for record,y in input_grid():
            v=y[:,:n]
            r=dict(**record,n=n,controls=len(u),orientations=len(v),n0=int(sum(d0>q)),
                   q50=np.median(q),q_target=norm(c['target'][:n]),med_signal=np.median(norm(v)))
            for sign,label in [(1,'positive'),(-1,'reflected')]:
                flags=norm(u[:,None,:]+sign*v[None,:,:])>q[:,None]
                r[label]=flags.mean()
                r[label+'_weakest']=flags.mean(axis=0).min()
                r[label+'_strongest']=flags.mean(axis=0).max()
                r[label+'_se']=flags.mean(axis=1).std(ddof=1)/np.sqrt(len(u))
            # A 180-degree rotation should approximately swap the two signs.
            rows.append(r)
    return rows
if __name__=='__main__':
    assert __debug__
    c=old.setup()
    audit=pd.DataFrame([r for n in [2,4,6]for r in trial(c,n)])
    print(audit[audit.scale.eq('mid')].round(3).to_string(index=False))
    x=pd.DataFrame(power(c))
    print(x[(x.n==4)&x.mass.isin([.076,.080,.090,.10])&x.sep.isin([.2,.4,.6])][
        ['mass','sep','dK','med_signal','positive','reflected','positive_se']].round(3).to_string(index=False))
    base.tab('empirical_coverage.csv',audit)
    base.tab('empirical_sensitivity.csv',x)
