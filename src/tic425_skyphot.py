"""SkyMapper cycle 3. Measure the star B 62.61 arcsec from A and other neighbors.

Use short-exposure frames. Fixed (sky radius) apertures and joint analytic
models. Core saturation rejects brightness comparisons. Field distortions and
seeing are shared approximately. All results are relative to other nights.
"""
from tic425_skymapper import *
from types import SimpleNamespace
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from scipy.ndimage import median_filter
import glob
from functools import lru_cache
from astropy.stats import mad_std
S0=0;B=135;C=141;D=152;F=310
IDS=[S0,B,C,D,F]
def frames():
    return pd.read_csv(P/'skymapper.csv')
def req():
    f=next(Path('results/bright/validation/425561347').glob('*main_clean_1_1500000_9_stars.csv'))
    df=pd.read_csv(f)
    df=df[df.tdepth>0].copy()
    z=sources()
    cos=np.cos(np.deg2rad(-32.35))
    dist,idx=cKDTree(np.c_[z.ra*cos,z.dec]).query(np.c_[df.ra*cos,df.dec])
    assert np.max(dist)*3600.<1.
    df['j']=idx;df['G']=z.phot_g_mean_mag.values[idx]
    return df.sort_values('j')
def schedule():
    from tic425_joint import ensemble
    times=pd.read_csv(P/'times.csv')
    draws=ensemble('rotation')
    result=[]
    for i,r in times[abs(times.hours)<4].iterrows():
        fname=A/f'sm_{r.unique_image_id}.fits'
        h=fits.getheader(fname)
        date=Time(h['MJD-OBS'],format='mjd',scale='utc')
        t=Time(h['DATE-OBS'],format='isot',scale='utc')
        ref=Time(r.mjd_obs,format='mjd',scale='utc')
        meta=dict(file=fname.name,bt=r.bt,band=r.band,seconds=r.exptime,utc_header=t.isot,mjd_header=date.mjd,
                  offset_s=(date-ref).sec,date_diff=(date-t).sec)
        assert abs((date-ref).sec)<4. and r.exptime==h['EXPTIME']
        for j in range(3):
            v=str(j)
            cycle=np.rint((r.bt-draws['epoch'+v])/draws['period'+v])
            off=(r.bt-draws['epoch'+v]-cycle*draws['period'+v])*24.
            outer=draws['hours'+v]*.5
            inner=outer-draws['ingress'+v]/60.
            l,mid,u=np.quantile(off,[.025,.5,.975])
            result.append(dict(**meta,sig=j,cycle=int(cycle.median()),h025=l,h=mid,h975=u,infrac=(abs(off)<outer).mean(),full=(abs(off)<inner).mean()))
    tab=pd.DataFrame(result);tab.to_csv(P/'checktimes.csv',index=False)
    print(tab.query('sig==0 or infrac>0.01')[['band','utc_header','sig','cycle','h025','h','h975','infrac','full']].round(5).to_string(index=False))
def shell(a,j,r0=0.,r1=6.,avoid=True):
    x0,y0=a.xy[j]
    i=int(np.ceil(r1/a.sc))+2
    win=np.s_[max(0,int(y0)-i):min(a.data.shape[0],int(y0)+i+1),max(0,int(x0)-i):min(a.data.shape[1],int(x0)+i+1)]
    y,x=np.mgrid[win]
    dx=x-x0;dy=y-y0
    r=np.hypot(dx,dy)*a.sc
    used=(r>=r0)&(r<r1)&np.isfinite(a.data[win])&(a.data[win]<a.sat)
    if avoid:
        for q in np.where((np.linalg.norm(a.xy-a.xy[j],axis=1)*a.sc<r1+6.)&(a.mag<17.8))[0]:
            if q!=j:used&=np.hypot(x-a.xy[q][0],y-a.xy[q][1])*a.sc>4.
    return dx[used],dy[used],a.data[win][used]
def background(a,j):
    dx,dy,v=shell(a,j,13.,20.)
    if len(v)<100:return a.sky,a.sd
    med=np.nanmedian(v)
    sd=mad_std(v)
    for _ in range(3):
        good=(abs(v-med)<3.*max(sd,1.))
        med=v[good].mean()
        sd=v[good].std()
    return med,max(sd,1.)
def profile(dx,dy,alpha,b,c,beta):
    return (1.+((dx*np.exp(b)+c*dy)**2+(dy*np.exp(-b))**2)/alpha**2)**(-beta)
def estimate(a,j):
    x,y,s=shell(a,j,0.,min(8.,max(5.,1.6*a.qa)),avoid=True)
    bg,sd=background(a,j);s=s-bg
    near=(np.hypot(x,y)*a.sc<min(3.,a.qa))
    if near.sum()<16 or len(x)<75:return
    A=np.max(s[near])
    if A<8.*sd:return
    def residual(z):
        amp,u,v,alpha,b,c,beta,k=z
        p=amp*profile(x-u,y-v,alpha,b,c,beta)
        return (s-p-k)/np.sqrt(sd**2+np.maximum(0.,s)+(.009*p)**2)
    ini=np.r_[A,0.,0.,a.qa/a.sc*.95,0.,0.,2.8,0.]
    lo=np.r_[A*.6,-2.,-2.,.85,-.35,-.5,1.35,-4*sd]
    hi=np.r_[A*1.9,2.,2.,24.,.35,.5,8.,4*sd]
    fit=least_squares(residual,ini,bounds=[lo,hi],loss='soft_l1',f_scale=2.,ftol=1.e-7,x_scale='jac')
    amp,u,v,alpha,b,c,beta,k=fit.x
    fw=2.*alpha*np.sqrt(2.**(1./beta)-1.)
    flux=amp*np.pi*alpha**2/(beta-1.)
    return SimpleNamespace(j=j,amp=amp,ux=u,uy=v,alpha=alpha,b=b,c=c,beta=beta,fw=fw,flux=flux,rms=np.sqrt(np.mean(fit.fun**2)),bg=bg+k,sd=sd)
@lru_cache(75)
def load(file):
    r=frames().set_index('file').loc[file]
    h=fits.getheader(A/file);w=WCS(h,naxis=2)
    m=fits.getdata(A/file).astype(float)
    xy=w.all_world2pix(proj(r.epoch),0)
    mag=sources().phot_g_mean_mag.values
    a=SimpleNamespace(data=m,xy=xy,sc=r.scale,qa=r.qa,sky=np.nanmedian(m),sd=mad_std(m[np.isfinite(m)]),mag=mag,sat=r.sat,
            file=file,band=r.band,hours=r.hours,epoch=r.epoch,when='event'if abs(r.hours)<1.6 else ('base'if abs(r.hours)>4. else 'edge'))
    keep=(xy[:,0]>14)&(xy[:,0]<m.shape[1]-15)&(xy[:,1]>14)&(xy[:,1]<m.shape[0]-15)&(mag<16.)
    a.solved={}
    for j in np.where(keep)[0]:
        if (j==0 and not r.validA)or(j==B and not r.validB):continue
        core=shell(a,j,0.,2.,False)[2]
        if len(core)<40:continue
        fit=estimate(a,j)
        if fit is not None:a.solved[j]=fit
    if not a.solved:return a
    off=np.array([[q.ux,q.uy]for q in a.solved.values()])
    a.offset=np.median(off,axis=0)
    a.wcsxy=xy.copy()
    a.xy=xy+a.offset
    for j,q in a.solved.items():a.xy[j]=xy[j]+[q.ux,q.uy]
    return a
def ap(a,j,r=5.):
    dx,dy,s=shell(a,j,0.,r+1.,avoid=False)
    bg,sd=background(a,j)
    # smooth edge for subpixel sampling
    f=np.clip((r/a.sc+.5)-np.hypot(dx,dy),0.,1.)
    if f.sum()<.97*np.pi*(r/a.sc)**2:return np.nan,np.nan
    return f@(s-bg),np.sqrt(f**2@(np.maximum(s-bg,0.)+sd*sd))
def measure():
    rows=[];pars=[]
    for r in frames().query('band in ("g","r","i","z")').itertuples():
        a=load(r.file)
        for j,p in a.solved.items():
            tags=dict(file=a.file,epoch=r.epoch,hours=a.hours,band=a.band,j=j,when=a.when,qa=a.qa,fwhm=p.fw*a.sc)
            pars.append(dict(**tags,**{k:v for k,v in p.__dict__.items()if k!='j'}))
            for radius in [3.5,4.5,5.,6.,7.,11.,13.]:
                y,e=ap(a,j,radius)
                rows.append(dict(**tags,method=str(radius),flux=y,error=e))
            rows.append(dict(**tags,method='moffat',flux=p.flux,error=np.nan))
    df=pd.DataFrame(rows)
    df.to_csv(P/'aperture.csv',index=False)
    z=pd.DataFrame(pars);z.to_csv(P/'shape.csv',index=False)
    print(z.query('when=="event" and j in [0,135,141,5]')[['band','j','fwhm','ux','uy','amp','beta','sd','rms']].round(3).to_string(index=False))
    return df
def assess(df,out='ap_ratio'):
    rec=[]
    for (method,band),q in df.groupby(['method','band']):
        if not len(q[q.when=='event']):continue
        f=q.pivot_table(index=['file','when'],columns='j',values='flux').reset_index()
        for j,k in [(0,B),(0,C),(0,D),(B,C),(B,D),(0,F),(B,F),(D,C),(5,B),(5,0),(141,B)]:
            if j not in f or k not in f:continue
            r=f[j]/f[k]
            on=r[f.when=='event'];off=r[f.when=='base'].dropna()
            if len(off)<2 or not len(on)or not np.isfinite(on.iloc[0]):continue
            v=1.-on.iloc[0]/np.median(off)
            rec.append(dict(method=method,band=band,j=j,k=k,n=len(off),on=on.iloc[0],off=np.median(off),depth=v,
               mad=mad_std(off)/np.median(off),std=off.std()/np.median(off),low=1.-on.iloc[0]/off.min(),high=1.-on.iloc[0]/off.max()))
    a=pd.DataFrame(rec);a.to_csv(P/f'{out}.csv',index=False)
    print(a[(a.j==0)&(a.k==B)]['band method n depth std low high'.split()].round(5).to_string(index=False))
if __name__=='__main__':
    if 'clock'in sys.argv:schedule()
    if 'measure'in sys.argv:assess(measure())
