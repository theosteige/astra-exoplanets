"""Photometry only. Decide if the 3.8573-day trial is clearly too hot to explore.
Run from habitable-zone or from the coordinator workspace, with no later light curves.
"""
import numpy as np, pandas as pd, hashlib,json,sys
from pathlib import Path
R=Path(__file__).resolve().parents[1]; D=R/'provenance'/'left19'
U=R/'ultra211'/'data'/'catalogs'/'ucs_fundprop.csv'
P=3.8573
def rv(t):
    return np.polynomial.polynomial.polyval(np.asarray(t)-5780.,[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15])
def make():
    assert hashlib.sha256(U.read_bytes()).hexdigest()=='2ee86eb7241f8f2f2e87d2a8f402c20880437663d8a148e9238c51a059273f38'
    h=json.loads((D/'246404954.json').read_text())
    assert len(h['dr3']['rows'])==1 and h['source']==h['dr3']['rows'][0]['Source']
    plx=float(h['dr3']['rows'][0]['Plx'])
    sample=pd.read_csv(R/'k2/design/left19/sample.csv').set_index('epic').loc[246404954]
    assert abs(plx-sample.plx)<1.e-3
    # ExoFOP static 2MASS and WISE magnitudes, no variability/timing columns.
    dat=json.loads((D/'bands.json').read_text())
    j,k,w2=[dat[x][0]for x in ('J','K','WISE 4.6 micron')]
    mk=k+5*np.log10(plx)-10
    z=pd.read_csv(U,low_memory=False)
    z['mk']=z.Ks_2MASS+5*np.log10(z.plx_formula)-10
    z['jk']=z.J_2MASS-z.Ks_2MASS;z['kw']=z.Ks_2MASS-z.W2
    z['bc']=4.74-2.5*z.log_lbol_lsun-z.mk
    good=((z.age_category=='Field')&z.flag.isna()&(z.lbol_flag==False)&
       (z.plxerr_formula/z.plx_formula<.10)&(z.Kserr_2MASS<.06)&z.mk.between(8.5,10.4))
    u=z.loc[good,['name','mk','jk','kw','bc','teff_evo','mass_evo']].dropna().copy()
    assert len(u)==51 and not u.name.str.contains('233224').any()
    pos=u[['mk','jk','kw']].values
    delta=(pos-[mk,j-k,k-w2])/[.35,.11,.10]
    u['d']=np.linalg.norm(delta,axis=1)
    u['mass']=u.mass_evo/1047.35
    u['L']=10**(.4*(4.74-mk-u.bc))
    rows=[]
    for method,w in [('color',[.35,.11,.10]),('absK',[.35,np.inf,np.inf]),('colour_only',[np.inf,.11,.10])]:
        d=np.linalg.norm((pos[:,None]-pos[None,:])/w,axis=2)
        dp=np.linalg.norm((pos-[mk,j-k,k-w2])/w,axis=1)
        for n in [7,14,25]:
            # Each range represents dispersion across analogues. No prior on host age.
            lerr=u.bc.to_numpy()-np.median(u.bc.to_numpy()[np.argsort(d,axis=1)[:,1:n+1]],axis=1)
            x=u.iloc[np.argsort(dp)[:n]]
            L=x.L.median()
            for branch,m,temp in [('Mann',sample.mass,sample.t),('analogues',x.mass.median(),x.teff_evo.median())]:
                a=(m*(P/365.25)**2)**(1/3)
                limit=rv(temp)*a*a
                rows.append(dict(method=method,n=n,branch=branch,bc=x.bc.median(),
                    bc16=x.bc.quantile(.16),bc84=x.bc.quantile(.84),loo_med=np.median(lerr),
                    loo_rmse=np.sqrt(np.mean(lerr**2)),M=m,T=temp,a_AU=a,L=L,
                    critical_L=limit,S=L/a**2,recent_venus=rv(temp),L_over_critical=L/limit))
    table=pd.DataFrame(rows)
    print('MKs',mk,'sample',len(u))
    print(table.query("method=='color' and n==14").T.round(7))
    if '--write'in sys.argv:
        u.sort_values('d').to_csv(D/'analogs.csv',index=False)
        table.to_csv(D/'limits.csv',index=False)
    else:
        for n,x in [('analogs',u.sort_values('d')),('limits',table)]:
            pd.testing.assert_frame_equal(pd.read_csv(D/(n+'.csv')),x.reset_index(drop=True),check_dtype=False,atol=1.e-13)
if __name__=='__main__':make()
