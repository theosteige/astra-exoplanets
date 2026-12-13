"""Photometry of a single or coeval unresolved pair in MIST v1.2 isochrones.
Fixed q denotes the secondary to primary initial mass ratio. Chi squares
with calibrated floors are profiles for comparison, without probabilities.
"""
from hip_mist import *
from scipy.interpolate import RegularGridInterpolator,interp1d
from scipy.optimize import minimize
from dataclasses import dataclass,replace
from time import monotonic
OUT=Path('results/hip8152/host_comparison')
OUT.mkdir(exist_ok=True,parents=True)
BANDS='B V J H Ks G BP RP'.split()
COLS='initial_mass star_mass log_L log_Teff log_g [Fe/H] TESS Bessell_B Bessell_V 2MASS_J 2MASS_H 2MASS_Ks Gaia_G_EDR3 Gaia_BP_EDR3 Gaia_RP_EDR3'.split()
EXT=np.array([1.32,1.,.282,.19,.115,.82,1.05,.63])
SOLAR_TEFF=5772.
def gaia(rel):
    tab=pd.read_csv('data/gaia/dr%d_164767175_125.csv.gz'%rel,dtype={'source_id':'str'})
    s=tab[tab.source_id=='5140454049422547200']
    assert len(s)==1
    return s.iloc[0]
def observed():
    tic=json.loads(Path('ref/tic164767175.json').read_text())
    obs=[];errs=[]
    for b in ['B','V','J','H','K']:
        m,=[k for k in tic['magnitudes'] if k['band']==b]
        obs.append(float(m['value']))
        errs.append(float(m['value_e']))
    s=gaia(3)
    return np.r_[obs,s.phot_g_mean_mag,s.phot_bp_mean_mag,s.phot_rp_mean_mag],np.r_[errs,.003,.004,.004]
@dataclass
class Case:
    label:str
    primary:bool=False
    teff:float=5613.
    feh:float=-.15
    logg:float=4.38
    dteff:float=113.
    dfeh:float=.08
    dlogg:float=.10
    parallax:float=9.787149290513973
    broad:float=1.
    common:float=.015
    bv:bool=True
    av:float=.15
    spec:bool=True
    def __post_init__(self):
        self.y,self.err=observed()
        self.mu=10.-5.*np.log10(self.parallax)
        self.obs=self.y-self.mu
        self.s=np.r_[self.teff,self.logg,self.feh]
        self.w=np.r_[self.dteff,self.dlogg,self.dfeh]**(-2.)
        if not self.spec:self.w*=0.
        d=self.err**2+(np.r_[.04,.04,.03,.03,.03,.03,.03,.03]*self.broad)**2
        if not self.bv:d[0:2]=1e30
        self.C=np.diag(d)+(self.broad*self.common)**2
        self.W=np.linalg.inv(self.C)
        self.e=self.W@EXT/(EXT@self.W@EXT)
    def score(self,A,B=None):
        if B is None:
            model=A[...,7:]
            spec=A[...,3:6]
        else:
            r=10**(-.4*(B[...,7:]-A[...,7:]))
            model=A[...,7:]-2.5*np.log10(1.+r)
            spec=A[...,3:6] if self.primary else (A[...,3:6]+r[...,1:2]*B[...,3:6])/(1.+r[...,1:2])
        dr=model-self.obs
        a=np.clip(-(dr@self.e),0.,self.av)
        dr=dr+a[...,None]*EXT
        cphot=((dr@self.W)*dr).sum(axis=-1)
        cspec=((spec-self.s)**2@self.w)
        return cphot+cspec,a,dr,spec,cphot,cspec
def variants():
    c=Case('reference')
    assert np.isclose(c.parallax,gaia(4).parallax)
    return [c,replace(c,label='primary',primary=True),replace(c,label='TKS',teff=5530.,feh=-.09,dteff=110.,dfeh=.09,dlogg=1.e18),
        replace(c,label='noBV',bv=False),replace(c,label='noSpec',spec=False),replace(c,label='double',broad=2.),
        replace(c,label='DR3',parallax=gaia(3).parallax),replace(c,label='clear',av=0.),
        replace(c,label='loose',broad=2.,dteff=180.,dfeh=.15,dlogg=.20,av=.30)]
class Curves:
    """Interpolate at common evolutionary point across age, metallicity,
    then within an isochrone in mass. Avoid interpolation past the turnoff."""
    def __init__(self,spin,level=1):
        self.spin=spin
        d=pd.read_parquet(MIST/f'grid_{spin}.parquet')
        f=sorted(d['[Fe/H]_init'].unique());a=sorted(d.log10_isochrone_age_yr.unique())
        eep=np.arange(d.EEP.min(),d.EEP.max()+1)
        pl=np.full((len(f),len(a),len(eep),len(COLS)),np.nan)
        for (z,t),g in d.groupby(['[Fe/H]_init','log10_isochrone_age_yr']):
            assert np.all(np.diff(g.initial_mass.to_numpy())>=0)
            if np.any(np.diff(g.EEP.to_numpy())>1):
                g=g.set_index('EEP').reindex(np.arange(g.EEP.min(),g.EEP.max()+1)).interpolate().reset_index()
            # Replicate only the lower boundary, ensuring a common 0.1 M_sun minimum.
            start=g.EEP.min()-eep[0]
            pl[f.index(z),a.index(t),:start]=g[COLS].iloc[0].to_numpy()
            pl[f.index(z),a.index(t),start:start+len(g)]=g[COLS].to_numpy()
        rgi=RegularGridInterpolator((f,a),pl)
        self.rgi=rgi;self.eep=eep
        z0=np.linspace(-.75,.5,26*level+1)
        age=np.unique(np.r_[np.arange(8.7,np.log10(13.8e9),.025/level),np.log10(13.8e9)])
        g=np.stack(np.meshgrid(z0,age),axis=-1).reshape(-1,2)
        self.grid=g
        self.initgrid(g)
    def initgrid(self,g):
        pl=np.concatenate([self.rgi(x)for x in np.array_split(g,16)],axis=0)
        ind,j=np.nonzero(np.isfinite(pl[...,0]))
        v=pl[ind,j]
        ix=np.r_[True,(np.diff(v[:,0])>1.e-10)|(np.diff(ind)!=0)]
        self.ind=ind[ix]
        self.values=v[ix];self.values[:,3]=10.**self.values[:,3]
        self.key=self.values[:,0]+self.ind*2.
        assert (np.diff(self.key)>0.).all()
        V=self.values
        ok=(V[:,2]>-.78)&(V[:,2]<.23)&(V[:,3]>4050)&(V[:,3]<6880)&(V[:,4]>3.8)&(V[:,0]>.505)
        self.where=np.flatnonzero(ok)
        self.A=V[ok]
        self.coords=np.column_stack([g[self.ind[ok]],self.A[:,0]])
    def second(self,q):
        if q==0:return None
        v=self.A[:,0]*q
        assert (v>=.10).all() and q<=1
        k=v+2.*self.ind[self.where]
        b=np.minimum(self.where,np.searchsorted(self.key,k))
        a=b-1
        assert np.all(self.ind[a]==self.ind[b])
        mix=((k-self.key[a])/(self.key[b]-self.key[a]))[:,None]
        B=self.values[b]*mix+(1.-mix)*self.values[a]
        assert np.max(abs(B[:,0]-v))<1.e-9
        return B
    def exact(self,x,q):
        row=self.rgi(x[:2])[0]
        row=row[np.isfinite(row[:,0])]
        if len(row):row=row[np.r_[True,np.diff(row[:,0])>1.e-10]]
        if not len(row) or x[2]>row[-1,0] or x[2]<row[0,0]:return None,None
        def star(m):
            b=np.searchsorted(row[:,0],m);a=b-1
            w=(m-row[a,0])/(row[b,0]-row[a,0])
            out=row[a,:]*(1.-w)+row[b,:]*w
            out[3]=10.**out[3]
            return out
        return star(x[2]),(star(x[2]*q) if q else None)
    def optimize(self,case,q,p,start=2):
        ref=p.min()
        best=None
        def func(x):
            A,B=self.exact(x,q)
            if A is None or A[4]<3.8:return 1e6
            return case.score(A,B)[0]
        bounds=((-0.75,.5),(8.7,np.log10(13.8e9)),(.505,1.38))
        seeds=[]
        for i in np.argsort(p)[:500]:
            v=self.coords[i]
            if any(abs(v[0]-u[0])<.08 and abs(v[1]-u[1])<.25 for u in seeds):continue
            seeds.append(v)
            val=minimize(func,v,method='L-BFGS-B',bounds=bounds,options={'ftol':1e-10,'gtol':1e-7,'maxiter':120})
            x=val.x if val.fun<func(v) else v
            if best is None or func(x)<func(best):best=x
            if len(seeds)>=start:break
        A,B=self.exact(best,q)
        chi,av,dr,sm,cp,cs=case.score(A,B)
        def radius(v):return 10**(.5*v[2])*(SOLAR_TEFF/v[3])**2
        row=dict(spin=self.spin,scenario=case.label,q=q,chi=chi,coarse=ref,phot=cp,spec=cs,Av=av,z0=best[0],
            age=10**(best[1]-9.),mass=A[1],radius=radius(A),T=A[3],g=A[4],Z=A[5],L=10**A[2],
            Tspec=sm[0],gspec=sm[1],Zspec=sm[2],ftess=0.,fV=0.)
        if q:
            row.update(mass2=B[1],radius2=radius(B),T2=B[3],g2=B[4],Z2=B[5],L2=10**B[2],
                ftess=1./(1.+10**(.4*(B[6]-A[6]))),fV=1./(1.+10**(.4*(B[8]-A[8]))))
        row.update(dict(zip(['d'+b for b in BANDS],dr)))
        return row
def profile(spin='0.0',n=1):
    t=monotonic()
    obj=Curves(spin,n);cases=variants();rows=[]
    print(len(obj.A),len(obj.grid),flush=True)
    for q in np.r_[0.,np.linspace(.2,1.,33)]:
        B=obj.second(q)
        for c in cases:
            chi=c.score(obj.A,B)[0]
            row=obj.optimize(c,q,chi)
            rows.append(row)
            if c.label=='reference':
                print(spin,round(q,3),*[round(row[k],4)for k in ['chi','coarse','phot','spec','age','mass','radius','z0','Av','ftess']],round(monotonic()-t,1),flush=True)
    d=pd.DataFrame(rows)
    d['dchi']=d.chi-d.groupby('scenario').chi.transform('first')
    d.to_csv(OUT/f'sed_{spin}_{n}.csv',index=False)
    print(d.pivot(index='q',columns='scenario',values='dchi').iloc[::3].round(2))
    return d
if __name__=='__main__':
    for token in sys.argv[1:]:
        sp,n=token.split(':')
        profile(sp,int(n))

