"""Empirical main-sequence cross-check for the northern contaminant.

No additional probability is assigned and no branch is deleted. These are
upper envelopes over discrete templates, not deterministic bounds on all
stars. The calibrated TESS and red-band scales are relative to the 4800 K
K-dwarf reference model used for the two nearby bright stars.
"""
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[k]="1"
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from audit import HERE,require

def evaluate():
    f=pd.read_csv(HERE/'inputs/dwarf_field.csv').set_index('name')
    d=pd.read_csv(HERE/'inputs/dwarf_calibration.csv')
    syn=pd.read_csv(HERE/'checks/colours/synthetic.csv')
    require(len(d)==64 and len(syn)==2856,'input coverage')
    q=syn[(syn.j==2)&(syn.logg>=4)].copy()
    # Allow either of the simulated red bands. At every grid temperature
    # independently take the reddest ratio across gravity and extinction.
    q['T']=q.t_ppm/q.g_ppm
    q['Z']=q.zhigh/q.g_ppm
    def ratio(av,c):
        y=q[q.av<=av].groupby('temp')[c].max()
        require(y.index.min()<=d.kelvin.min()and y.index.max()>=d.kelvin.max(),'temperature extrapolation')
        return np.interp(d.kelvin,y.index,y)
    rows=[]
    for name,big in [('north','target'),('southeast','target'),('ref_neighbor','reference')]:
        star=f.loc[name]
        # A generous upper parallax is a lower distance, allowing fainter
        # absolute magnitudes. Ignore extinction in this cut, regardless
        # of the possibly large reddening allowed in the color test.
        for label,ns,av,spread,rad,mag in [
            ('mean',3.,.50,0.,0.,0.),
            ('broad',3.,.50,.50,.15,0.),
            ('severe',5.,1.5,.75,.20,.10),
            ('no_parallax',np.inf,4.,.75,.20,.10)]:
            p=star.parallax+ns*star.parallax_error+.10 if np.isfinite(star.parallax) else np.inf
            gp=1.e6*10.**(-.4*(star.phot_g_mean_mag-f.loc[big,'phot_g_mean_mag']-mag))
            # Simultaneously permit a fainter apparent magnitude for the
            # distance constraint and a brighter one for the flux allowance.
            cut=star.phot_g_mean_mag+mag-10.+5.*np.log10(p)
            T=ratio(av,'T')
            Z=ratio(av,'Z')
            # Single stars. The maximum possible loss assumes total extinction.
            one=d.M_G.to_numpy()-spread<=cut
            type_one=int(np.argmax(np.where(one,T,-1)))
            # Ordered pairs. Allow relative luminosities to shift in both directions.
            # A dark disk can cover no more than the eclipsed star's entire light.
            # For a monotone physical quadratic limb profile the central intensity
            # can approach twice the mean. Use that generous limit everywhere.
            g=10.**(-.4*d.M_G.to_numpy())
            r=d.radius_solar.to_numpy()
            area=((1.+rad)*r[None,:]/((1.-rad)*r[:,None]))**2
            frac=np.minimum(2.*area,1.)
            eclipse=total=red=-1.
            count=0
            for a in np.unique([-spread,0.,spread]):
                for b in np.unique([-spread,0.,spread]):
                    L=g[:,None]*10**(-.4*a)
                    R=g[None,:]*10**(-.4*b)
                    ok=(-2.5*np.log10(L+R)<=cut)
                    count+=int(ok.sum())
                    den=gp/(L+R)
                    t=den*(L*T[:,None]+R*T[None,:])
                    z=den*(L*Z[:,None]+R*Z[None,:])
                    loss=np.where(ok,den*L*T[:,None]*frac,-1)
                    if loss.max()>eclipse:
                        eclipse=loss.max()
                        i,j=np.unravel_index(np.argmax(loss),loss.shape)
                        combo=d.spectral_type.iloc[i]+' behind '+d.spectral_type.iloc[j]
                    total=max(total,t[ok].max())
                    red=max(red,z[ok].max())
            rows.append(dict(star=name,case=label,parallax_high=p,max_MG=cut,AV_max=av,mag_shift=spread,
                             r_shift=rad,G_error=mag,g_ppm=gp,n_pair_variants=count,
                             max_single_T=gp*T[type_one],single=d.spectral_type.iloc[type_one],
                             max_combined_T=total,max_binary_eclipse=eclipse,binary=combo,
                             max_z=max(red,gp*Z[one].max())))
    return pd.DataFrame(rows)

def run(out=None):
    df=evaluate()
    file='dwarfs.csv'
    if out is None:
        ref=pd.read_csv(HERE/'checks/colours'/file)
        pd.testing.assert_frame_equal(df,ref,rtol=1.e-6,atol=.002,check_exact=False)
    else:df.to_csv(out/file,index=False)
    print(df[['star','case','max_MG','max_single_T','max_combined_T','max_binary_eclipse','binary','max_z']].round(1).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--export',type=Path,help='write a table instead of checking the reference')
    run(p.parse_args().export)
