"""Fixed-time alias, coverage and missed-event test. Run after S110 test."""
from toi2493_signal import *
from math import gcd
from functools import lru_cache
from scipy.stats import median_abs_deviation
from astropy.time import Time
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy.constants import c
import astropy.units as u
SECTORS=[6,33,87,98,107,108,109,110]
def timing():
    # Remove the generic CCD clock term (half exposure already accounted for)
    # and use the projection of the Earth's barycentric position. Ignoring
    # the spacecraft position is conservative to ~1.4 s.
    with cut(110) as h:
        t=h[1].data['TIME'].astype(float)
        dt=h[1].data['TIMECORR'].astype(float)
    x=np.linspace(np.nanmin(t-dt)-.01,np.nanmax(t-dt)+.01,501)
    earth=get_body_barycentric('earth',Time(x+2457000.,format='jd',scale='tdb'))
    n=SkyCoord(*XY,unit='deg').cartesian.xyz
    dx=((n@earth.xyz)/c).to_value(u.d)
    return t,np.interp(t-dt,x,dx)-dt
@lru_cache(32)
def series(sec,kind='pdc',ffi='plane2',correct=True):
    if sec==6:
        a=qlp(TIC,sec)
        t,y,q,e=[a[i] for i in ['TIME','KSPSAP_FLUX','QUALITY','KSPSAP_FLUX_ERR']]
        ok=np.isfinite(t+y)&(q==0)
        val=y[ok]
        return pd.DataFrame(dict(time=t[ok],y=val/np.median(val),unc=np.full(len(val),mad1(val/np.median(val)))))
    if sec==110:
        a=table()
        t=a.time.to_numpy()
        if correct:t=t+np.interp(t,*timing())
        return a.assign(time=t,y=a[ffi]/a[ffi].median(),unc=mad1(a[ffi].to_numpy()/a[ffi].median()))
    a=local(TIC,sec)
    f='PDCSAP_FLUX' if kind=='pdc' else 'SAP_FLUX'
    t,y,q,e=[a[i] for i in ['TIME',f,'QUALITY',f+'_ERR']]
    ok=np.isfinite(t+y+e)&(q==0)&(y>0)&(e>0)
    ref=median_filter(y[ok],size=41,mode='nearest')
    bad=np.flatnonzero(ok)[abs(y[ok]/ref-1)>.035]
    ok[bad]=False
    norm=np.median(y[ok])
    return pd.DataFrame(dict(time=t[ok],y=y[ok]/norm,unc=e[ok]/norm))
def binobs(a,n):
    if n==1:return a
    g=np.floor(a.time.to_numpy()*1440/n).astype(int)
    return a.assign(unc2=a.unc**2).groupby(g).agg(time=('time','mean'),y=('y','mean'),unc2=('unc2','sum'),n=('time','size')).assign(unc=lambda x:np.sqrt(x.unc2)/x.n)
def check(a,mid,sec,width=WIDTH,span=.9,rich=False,mult=1):
    sub=a[(abs(a.time-mid)<span)]
    time=sub.time.to_numpy()-mid
    ncad=(48 if sec==6 else 432 if sec==110 else 720)
    count=round(ncad*width)
    cover=(abs(time)<width/2).sum()/count
    before=((time<-.58*width)&(time>-1.65*width)).sum()/count
    after=((time>.58*width)&(time<1.65*width)).sum()/count
    result=dict(sec=sec,mid=mid,coverage=cover,before=before,after=after,ok=False)
    if cover<.46 or before<.40 or after<.40:return result
    n=6 if sec not in [6,110] and not rich else 1
    d=binobs(sub,n)
    sig=mad1(sub.y.to_numpy())*1e6
    # estimate point scatter with differenced data, follow local formal variation
    e=d.unc.to_numpy()*sig/np.median(sub.unc.to_numpy())
    t=d.time.to_numpy()-mid
    y=(d.y.to_numpy()/np.median(d.y)-1)*1e6
    M=baseline(d,mid,'linear')
    offsets=np.array([0.]) if not rich else np.arange(-45.,46,3)/1440.
    tx=trapezoid(t[:,None]-offsets,width)
    L,g,B,C=cells(t,y,e,M,tx,rich)
    centered=np.flatnonzero(abs(offsets)<1e-9)
    dep,se,lfree,wt=mixture(L,B[:,centered],C[:,centered])
    fixed=logsumexp(L[:,None]+B*1620-C*(.5*1620**2),axis=0)-logsumexp(L)
    f1=mixture(L,B[:,centered],C[:,centered],1620,220)[2]
    dep2,se2,lnpred,w=mixture(L,B,C,1620,220)
    shift=(w.sum(0)@offsets)*1440.
    sdev=np.sqrt(max(0.,w.sum(0)@(1440*offsets)**2-shift**2))
    return dict(**{**result,'ok':True},depth=dep,err=se,snr=dep/se,sigma=sig,
        free=lfree,fixed=fixed[centered][0],pred=f1,fixed_high=fixed.max(),pred_shift=lnpred,
        shift_min=shift,std_min=sdev)
def main():
    rows=[]
    for j in range(1,14):
        for sec in SECTORS:
            a=series(sec)
            a0,a1=a.time.iloc[[0,-1]]
            for r in range(int(np.ceil((a0-TREF-.25)*j/P)),int(np.floor((a1-TREF+.25)*j/P))+1):
                if gcd(j,r)!=1:continue
                mid=TREF+P*r/j
                rows.append(dict(div=j,cycle_num=r,period=P/j,**check(a,mid,sec,rich=True)))
        d=pd.DataFrame(rows)
        d.to_csv(out/'alias_windows.csv',index=False)
        good=d[(j%d['div']==0)&((d['div']>1)|(j==1))&d.ok]
        print(j,len(good),'sum predicted',round(good.pred.sum(),2),'pred with free shift',round(good.pred_shift.sum(),2))
    print(d[d['div']<4][['div','sec','mid','coverage','depth','err','pred','pred_shift','shift_min','std_min']].round(3).to_string(index=False))
def fold(jmax=157):
    # Prime factors suffice, since P/a requires all transits of P/a' for
    # every divisor a' of a. For a>=14, check many P/a transits using
    # nonoverlapping local baselines at the original duration. Omit central
    # events. Keep de-trended mean and across-event median uncertainties.
    rows=[]
    for j in [i for i in range(2,jmax+1) if all(i%k for k in range(2,int(np.sqrt(i))+1))]:
        p=P/j
        for sec in SECTORS[1:-1]:
            a=series(sec)
            t=a.time.to_numpy()
            y=a.y.to_numpy()*1e6
            for r in range(int(np.ceil((t.min()-TREF)*j/P)),int(np.floor((t.max()-TREF)*j/P))+1):
                if r%j==0:continue
                mid=TREF+p*r
                span=min(.654,.497*p)
                sel=slice(*np.searchsorted(t,[mid-span,mid+span]))
                x=t[sel]-mid
                n=round(WIDTH*720)
                if sum(abs(x)<.5*WIDTH)<.7*n:continue
                avail=720*(span-.58*WIDTH)
                if sum(x<-.58*WIDTH)<avail*.5 or sum(x>.58*WIDTH)<avail*.5:continue
                mat=np.stack([np.ones(len(x)),x,-trapezoid(x)],1)
                h=np.linalg.pinv(mat)
                beta=h@y[sel]
                e=y[sel]-mat@beta
                se=np.sqrt(np.sum(np.bincount(((x+span)*48).astype(int),weights=e*h[2])**2))
                rows.append(dict(div=j,period=p,sec=sec,mid=mid,depth=beta[2],err=se))
    d=pd.DataFrame(rows)
    tab=d.groupby('div').agg(p=('period','mean'),n=('sec','size'),nsec=('sec','nunique'),median=('depth','median'),m=('depth','mean'),sd=('depth','std'),err=('err','median'))
    tab['se']=tab.sd/np.sqrt(tab.n)
    d.to_csv(out/'alias_fast_events.csv',index=False)
    tab.to_csv(out/'alias_primes.csv')
    print(tab.head(9).round(2),tab.tail(2).round(2))
if __name__=='__main__':
    if 'small' in sys.argv:main()
    if 'primes' in sys.argv:fold()

