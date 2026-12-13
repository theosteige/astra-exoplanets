"""Historical plates as a crowding check. No magnitude limits from saturated data.
Nominal astrometry from Gaia DR4; apply proper motion, then correct the plate WCS
by registering independent field stars. Only relative offsets are used here.
"""
from hip_archive import *
from astropy.wcs import FITSFixedWarning
from scipy.ndimage import map_coordinates,gaussian_filter
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
from scipy.signal import find_peaks
import warnings
warnings.simplefilter('ignore',FITSFixedWarning)
def propagate(a,year):
    d=(year-a.ref_epoch.fillna(2017.5))/3.6e6
    return np.c_[(a.ra+d*a.pmra.fillna(0)/np.cos(np.deg2rad(a.dec))),a.dec+d*a.pmdec.fillna(0)]
def target(year):
    a=pd.read_csv(G/'hip_unrestricted.csv.gz')
    return propagate(a[a.source_id==GID],year)[0]
def skypos(x,y,ra,dec):
    return np.column_stack([3600.*(x-ra)*np.cos(np.radians(dec)),(y-dec)*3600.])
def affinee(a,b):
    design=np.c_[np.ones(len(a)),a]
    coeff=np.zeros((3,2))
    use=np.ones(len(a),bool)
    for j in range(6):
        coeff=np.linalg.lstsq(design[use],b[use]-a[use],rcond=None)[0]
        r=np.linalg.norm(a+design@coeff-b,axis=1)
        use=r<max(np.median(r[use])*2.8,.8)
        if use.sum()<8:raise ValueError('poor plate match')
    return lambda p:p+np.c_[np.ones(len(p)),p]@coeff,use,np.median(r[use])
def radsym(arr,xx,yy,x0,y0,mask):
    # Favor the edge of the saturated core. A wing centroid is for diagnostics only.
    def fn(p):
        x,y=p
        other=map_coordinates(arr,[2*y-yy[mask],2*x-xx[mask]],order=1,mode='nearest')
        return (arr[mask]-other)/500.
    return least_squares(fn,[x0,y0],loss='soft_l1',bounds=([x0-3.,y0-3.],[x0+3.,y0+3.])).x
def examine(survey):
    f=ARC/(survey+'.fits')
    h=fits.getheader(f);a=fits.getdata(f).astype(float)
    # Two POSS-I header UT times have minutes >=60. Use calendar date only.
    ep=h.get('EPOCH') or Time(h['DATE-OBS'][:10]).jyear
    w=WCS(h);scale=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600.
    band=h['BANDPASS']
    yy,xx=np.indices(a.shape);tab=pd.read_csv(G/'dr4_hip_sky_670.csv.gz')
    mag=tab.phot_g_mean_mag.values;ma=np.isfinite(mag)
    xy=propagate(tab,ep);pa=w.all_world2pix(xy,0)
    minsep=cKDTree(pa).query(pa,k=2)[0][:,-1]
    near=((pa>20)&(pa<np.array(a.shape)[::-1]-20)).all(1)
    use=(mag<17.25)&(mag>11.)&near&(minsep>7.5/scale)
    pos=[]
    for x,y in pa[use]:
        box=(xx-x)**2+(yy-y)**2
        core=box<(5./scale)**2
        outer=(box>(6./scale)**2)&(box<(10./scale)**2)
        z=np.median(a[outer]);weights=np.maximum(0.,a[core]-z-220.)
        if weights.sum()>0:pos.append([np.average(v[core],weights=weights**1.6) for v in [xx,yy]])
        else:pos.append([x,y])
    trans,ok,err=affinee(pa[use],np.array(pos))
    before,epoch=target(ep),target(2026.75)
    p0,p1=trans(w.all_world2pix(np.array([before,epoch]),0))
    midx,midy=p0
    cenmask=(xx-midx)**2+(yy-midy)**2<(15./scale)**2
    cx,cy=radsym(a,xx,yy,*p0,cenmask)
    d=np.hypot(xx-cx,yy-cy)*scale
    theta=np.arctan2(p1[1]-cy,p1[0]-cx)
    th=np.arctan2(yy-cy,xx-cx)-theta
    sep=scale*np.linalg.norm(p1-[cx,cy])
    # Compare intensities at the 2026 position with other position angles
    # in the same stellar halo. Photography has a nonlinear response.
    def wrap(r):return np.arctan2(np.sin(r),np.cos(r))
    m=(d<21.)&(abs(wrap(th))*d>2.7)
    theta0=np.linspace(-np.pi,np.pi,1440,endpoint=False)
    rr=np.arange(0.,21.,.1)/scale
    samples=map_coordinates(a,[cy+rr[:,None]*np.sin(theta+theta0),cx+rr[:,None]*np.cos(theta+theta0)],order=1)
    profile=np.median(samples,axis=1)
    z=a-np.interp(d,rr*scale,profile)
    alpha=2.*np.pi*np.arange(60)/60.
    val=[]
    for an in alpha:
        off=np.hypot(xx-cx-(sep/scale)*np.cos(theta+an),yy-cy-(sep/scale)*np.sin(theta+an))
        u=off<4./scale
        k=np.exp(-.5*((off[u]*scale)/1.35)**2)
        val.append(k@z[u]/k.sum())
    val=np.array(val);field=val[abs(wrap(alpha))*sep>3.5]
    center=float(np.median(field));noise=1.4826*np.median(abs(field-center))
    raw=map_coordinates(a,p1[::-1,None],order=1)[0]
    bg=np.median(a[(d>30)&(d<80)])
    # Check rough sensitivity on actual field stars without extrapolating their
    # photographic response into the target's much brighter halo.
    other=[];magcut=near&(mag>=14)&(mag<19.8)&(minsep*scale>9)
    for j,(x,y) in zip(np.flatnonzero(magcut),trans(pa[magcut])):
        sl=np.s_[int(y)-14:int(y)+15,int(x)-14:int(x)+15]
        r=np.hypot(xx[sl]-x,yy[sl]-y)*scale
        q=(r>5.)&(r<10.)
        g=np.exp(-.5*(r/1.35)**2)
        peak=np.sum((a[sl]-np.median(a[sl][q]))*g)/g.sum()
        other.append([int(tab.source_id.iloc[j]),mag[j],tab.bp_rp.iloc[j],x,y,peak])
    stars=pd.DataFrame(other,columns=['sid','G','color','x','y','signal'])
    stars.to_csv(REG/(survey+'_field.csv'),index=False)
    maggroup=stars[stars.G.between(16.5,18.)]
    # A sky grid for visual examination registered to the 2026 position.
    t=np.arange(-31.,31.01,.35);east,north=np.meshgrid(-t,t)
    points=trans(w.all_world2pix(np.column_stack([epoch[0]+east.ravel()/(3600*np.cos(np.deg2rad(epoch[1]))),epoch[1]+north.ravel()/3600]),0))
    def stamp(z):return map_coordinates(z,points[:,::-1].T,order=1).reshape(east.shape)
    a0,d0=skypos([before[0]],np.array([before[1]]),*epoch)[0]
    np.savez_compressed(REG/(survey+'_stamp.npz'),m=stamp(a),res=stamp(z),t=t,epoch=ep,e=a0,n=d0)
    return dict(survey=survey,plate=h['PLATEID'],year=ep,scale=scale,n_ref=ok.sum(),align50=err*scale,host_diff=np.linalg.norm([cx-midx,cy-midy])*scale,
                sep=sep,pred=np.hypot(a0,d0),sky=bg,raw=raw,core=np.median(a[d<2.5]),wing=(raw-bg)/(np.median(a[d<2.5])-bg),
                residual=val[0]-center,angular_scatter=noise,z=(val[0]-center)/max(.1,noise),n16=len(maggroup),control16=maggroup.signal.median())
def run():
    q=pd.DataFrame([examine(f.stem) for f in sorted(ARC.glob('*.fits'))])
    q.to_csv(REG/'plates.csv',index=False)
    print(q.round(2).to_string(index=False))
if __name__=='__main__':run()

