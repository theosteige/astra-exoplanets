"""Angular support for unresolved companions as the star moves.
Use positive dimming depth. f denotes the contaminating fraction of total
light (before eclipse). A completely disappearing source needs f>=depth.
Only indicative contrast loci. Do not interpret areas as detection probabilities.
"""
from hip_contrast_data import *
from astropy.io.votable import parse_single_table
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import units as u
import pandas as pd
from scipy.interpolate import PchipInterpolator
from functools import lru_cache
# Approximate filter passbands to transfer contrast from TESS. Integration
# is in photon counts, using the tabulated TESS response and flat narrow bands.
BOX={'g832':(8120.,8520.),'g562':(5350.,5890.),'w832':(8120.,8520.),
     'w562':(5400.,5840.),'pbr':(21490.,21830.),'blue':(4000.,4720.),
     'green':(4600.,6800.),'red':(6800.,7890.),'I':(7345.,10235.)}
BANDS=list(BOX)[:5]
DATES={'g':'2019-10-15','w':'2019-01-21','p':'2018-12-22','s':'2019-07-14',
       'old':'1951-09-03','gdr4':'2017-07-02','s30':'2020-09-23','s97':'2025-10-01','s107':'2026-08-23','s108':'2026-10-03','next':'2026-12-23'}
FLOOR={'g832':.05,'g562':.05,'w832':.10,'w562':.10,'pbr':.124}
def passbands():
    tt=parse_single_table(SP/'tess.xml').to_table()
    return np.array(tt['Wavelength']),np.array(tt['Transmission'])
def fluxes(t):
    f=SP/f'phoenixm00_{t}.fits'
    if not f.exists():return []
    wt,xt=passbands()
    rows=[]
    with fits.open(f) as h:
        a=h[1].data
        w=a['WAVELENGTH'].astype(float)
        use=(w>=3700.)&(w<=22400.)
        w=w[use]
        assert np.all(np.diff(w)>0)
        resp=np.interp(w,wt,xt,left=0.,right=0.)
        for lg in [35,40,45,50]:
            if 'g'+str(lg) not in a.names:continue
            z=a['g'+str(lg)][use].astype(float)*w
            if np.max(z)<=0:continue
            tess=np.trapezoid(z*resp,w)
            q=dict(teff=t,logg=lg/10,T=tess)
            for band,(lo,hi) in BOX.items():
                grid=np.r_[lo,w[(w>lo)&(w<hi)],hi]
                q[band]=np.trapezoid(np.interp(grid,w,z),grid)
            rows.append(q)
    return rows
def colorgrid():
    df=pd.DataFrame([r for t in TEMPS for r in fluxes(t)])
    assert df['T'].min()>0.
    a=df[(df.teff==5600)&(df.logg==4.5)].iloc[0]
    for b in BOX:
        df['d_'+b]=-2.5*np.log10((df[b]/df['T'])/(a[b]/a['T']))
    df.to_csv(PC/'photons.csv',index=False)
    return df
def dwarf():
    rows=[]
    for line in (SP/'dwarf.txt').read_text().splitlines():
        a=line.split()
        if len(a)!=32 or a[0]!=a[-1] or not a[0].endswith('V'):continue
        try:r=dict(spec=a[0],teff=int(a[1]),r=float(a[6]),m=float(a[30]),MG=float(a[13]))
        except ValueError:continue
        if 2400<=r['teff']<=9000:rows.append(r)
    d=pd.DataFrame(rows).sort_values('m').reset_index(drop=True)
    d['logg']=np.log10(2.742e4*d.m/d.r**2)
    a=pd.read_csv(PC/'photons.csv')
    # Interpolate log surface photon count first in T, then in log g.
    for k in ['T']+list(BOX):
        grid={m:np.interp(d.teff,x.teff,np.log(x[k])) for m,x in a.sort_values('teff').groupby('logg')}
        lg=np.array(list(grid))
        y=np.stack(list(grid.values())).T
        d[k]=[np.exp(np.interp(g,lg,v)) for g,v in zip(d.logg,y)]
    d.to_csv(PC/'main_sequence.csv',index=False)
    return d
@lru_cache(None)
def source():
    a=pd.read_csv('data/gaia/dr4_164767175_125.csv.gz',dtype={'source_id':str})
    return a[a.source_id=='5140454049422547200'].iloc[0]
def centers(t):
    # East and north relative to Gaia DR4 catalogue position in arcsec.
    # Shift plane at 2017.5 plus annual parallax. A relative approximation
    # neglecting perspective acceleration, <1 mas over the imaging interval.
    a=source();ar,dc=np.deg2rad([a.ra,a.dec])
    east=np.r_[-np.sin(ar),np.cos(ar),0.]
    north=np.r_[-np.sin(dc)*np.cos(ar),-np.sin(dc)*np.sin(ar),np.cos(dc)]
    eu=get_body_barycentric('earth',t).xyz.to_value(u.au)
    dt=t.tcb.jyear-a.ref_epoch
    return np.stack([(a.pmra*dt-a.parallax*(east@eu)),(a.pmdec*dt-a.parallax*(north@eu))],axis=-1)*.001
def positions():
    meta=pd.read_csv(PC.parent/'spectra/sky_meta.csv')
    names={**DATES,**{'ESO'+str(i):date for i,date in zip(meta.idx,meta.date)}}
    dates=[s if 'T' in s else s+'T06:00:00' for s in names.values()]
    t=Time(dates,format='isot',scale='utc')
    pos=centers(t)
    off=pos-pos[list(names).index('s108')]
    df=pd.DataFrame(dict(key=list(names),date=dates,e_gaia=pos[:,0],n_gaia=pos[:,1],
                      east=off[:,0],north=off[:,1],sep=np.linalg.norm(off,axis=1))).set_index('key')
    df.to_csv(PC/'epochs.csv')
    return df
@lru_cache(None)
def curve(b):
    v=np.loadtxt('data/validation/'+b+'.csv',delimiter=',')
    assert np.min(np.diff(v[:,1]))>=0.
    return v
def inside(b,mag):
    # Inner boundary at which the reported curve meets the demanded contrast.
    v=curve(b)
    if mag>v[-1,1]:return np.inf
    j=np.searchsorted(v[:,1],mag)
    s=0. if j<=0 else np.interp(mag,v[j-1:j+1,1],v[j-1:j+1,0])
    return max(FLOOR[b],s)
def annuli(f,c,loss=0):
    dm=-2.5*np.log10(f/(1.-f))
    inner={b:inside(b,dm+c['d_'+b]+loss) for b in BANDS}
    return inner
def locus(df,inner,moving=False,radius=5.,n=2400):
    # Exact polar integration to discretization in angle. Ray from Gemini
    # location intersects each exclusion annulus. Subtract intervals by
    # sampling the remaining radial intervals between intersection radii.
    # Keep all viable disjoint intervals, including locations off a speckle chip.
    gen=df.loc['g',['east','north']].to_numpy(float)
    center=gen if not moving else np.zeros(2)
    theta=np.arange(0,n)*2*np.pi/n
    direction=np.stack([np.cos(theta),np.sin(theta)],axis=1)
    def rel(key):
        return center-(df.loc[key,['east','north']].to_numpy(float) if not moving else np.zeros(2))
    def intersection(p,r):
        v=direction@p
        z=v*v-(p@p-r*r)
        w=np.sqrt(np.maximum(z,0.))
        return [np.where(z>=0.,np.maximum(0.,a),0.) for a in [-v-w,-v+w]]
    edge=[np.zeros(n)]+intersection(center,radius)
    bounds=[]
    for b in BANDS:
        if not np.isfinite(inner[b]):continue
        d=rel(b[0]);bounds.append((d,inner[b],curve(b)[-1,0]))
        for r in (inner[b],curve(b)[-1,0]):edge.extend(intersection(d,r))
    z=np.sort(np.stack(edge,axis=1),axis=1)
    lo=z[:,:-1];hi=z[:,1:]
    mid=direction[:,None,:]*(.5*(lo+hi))[:,:,None]
    keep=((hi-lo)>1.e-9)&(np.sum((mid+center)**2,axis=2)<radius**2)
    for d,l,h in bounds:
        r2=np.sum((mid+d)**2,axis=-1)
        keep&=((r2<l*l)|(r2>h*h))
    area=np.pi/n*np.sum((hi**2-lo**2)[keep])
    if area<1.e-15:return {'area':0.}
    end=np.concatenate([(direction[:,None,:]*x[:,:,None])[keep] for x in (lo,hi)])
    info=dict(area=area,inner_area=np.pi/n*np.sum((hi**2-lo**2)[keep&(hi<=1.17+1.e-9)]),
              rmin=lo[keep].min(),rmax=hi[keep].max(),e_min=end[:,0].min()+center[0],e_max=end[:,0].max()+center[0],
              n_min=end[:,1].min()+center[1],n_max=end[:,1].max()+center[1])
    for k in ('p','w','s30','s97','s108','next','ESO16','ESO0'):
        sep=np.linalg.norm(end+rel(k),axis=1)
        info[k+'_min']=sep.min();info[k+'_max']=sep.max()
        # A closed disk may contain its center. Correct potential minima
        # at interior points by checking whether the star is permitted.
        a=-rel(k)
        if np.hypot(*(a+center))<=radius and all(not (l<=np.hypot(*(a+d))<=h) for d,l,h in bounds):
            info[k+'_min']=0.
    return info
def table():
    phot=colorgrid();d=dwarf();e=positions()
    print('grid',len(phot),'dwarfs',len(d),d.iloc[[0,-1]].spec.tolist(),flush=True)
    c=phot[((phot.logg==4.5)&(phot.teff>=4000))|((phot.logg==5.)&(phot.teff<4000))]
    print(c[c.teff.isin([2600,3200,3600,4400,5600,7000,9000])][['teff','d_g832','d_g562','d_pbr','d_green']].round(3).to_string(index=False))
    print('position',e.iloc[:11,:].round(3)[['east','north','sep']].to_string())
    rows=[]
    for f in [.0008,.0016,.0025,.005,.01,.02,.05,.08,.1,.2,.4]:
        for _,a in c[c.teff.isin([2400,2600,3000,3200,3500,3600,4000,4400,4800,5200,5600,6000,7000,8000,9000])].iterrows():
            for loss in [0.,.5,1.]:
                ins=annuli(f,a,loss)
                for moving in [False,True]:
                    row=dict(f=f,dm=-2.5*np.log10(f/(1.-f)),teff=a.teff,logg=a.logg,moving=moving,loss=loss,**ins,**locus(e,ins,moving,5.,900))
                    rows.append(row)
    z=pd.DataFrame(rows)
    z.to_csv(PC/'loci.csv',index=False)
    print(z.query('f==.08 and not moving and loss==0')[['teff','area','g832','w832','pbr','s108_min','s108_max','ESO16_max','ESO0_max']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':table()

