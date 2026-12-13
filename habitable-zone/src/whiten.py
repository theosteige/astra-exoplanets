"""Complementary matched filtering for TESS on a near-uniform eight-minute grid.

Use both flux extractions, a robust rough baseline and a colored-noise spectrum
at the sector level. Rank paired peaks by searching integer cycle counts. Flux
extractions share photons. Treat the product as a single time series. The
filter approximates gaps and edges. Always refit actual cadences for inference.
"""
from find import *
from scipy.ndimage import gaussian_filter1d,median_filter
from scipy.fft import rfft,irfft,next_fast_len
import gzip
from select_stars import sha
from types import SimpleNamespace
import warnings
STEP=1/180.
CONTROL_MASK={150428135:[(16.0511039,1821.6219,1.399),(9.97722,1880.0994,2.13)],
              44898913:[(2.7299025,2447.82637,.8457)],
              235678745:[(17.664866,1692.799727,2.7645)]}
def smooth(x,n):
    return uniform_filter1d(x,2*(n//2)+1,mode='constant')
def center(x):
    return (x/np.median(x)-1.)*1.e6
def clean(x,good,n):
    # Fit an iteratively clipped, symmetric baseline longer than a transit.
    # No one-sided masking or clipping, including at high-amplitude variations.
    sd=max(10.,mad(np.diff(x)[good[:-1]&good[1:]])/np.sqrt(2.))
    w=good.astype(float)
    for j in range(3):
        mu=smooth(x*w,n)/np.maximum(.035,smooth(w,n))
        if j==2:break
        res=(x-mu)*good
        sig=max(sd,mad(res[good]))
        w=np.maximum(.003,1-(res/(4.*sig))**2)**2*good
    u=(x-mu)*good
    # Suppress one- or two-sample impulses separately from large smooth events.
    ref=median_filter(u,size=5,mode='nearest')
    u=ref+np.clip(u-ref,-5.25*sd,5.25*sd)
    return u,sd
def make_part(m,t,f,s,n,d0,mask=(),inject=None,channel='blend'):
    if len(t)<500:return
    ix=np.rint((t-t[0])/STEP).astype('i')
    if ix.max()>10000 or ix.max()<450:return
    if len(mask):
        for p,b,dh in mask:
            n=np.where(abs(delta(t,p,b))<dh/24*.85,0.,n)
    weight=np.bincount(ix,weights=n/4)
    ma=weight>.45
    if sum(ma)<450:return
    ref=np.median(t-ix*STEP)
    times=ref+np.arange(len(ma))*STEP
    # Apply synthetic signals before detrending. Blend contamination attenuates SAP.
    crowd=m.get('CROWDSAP',1.)
    crowd=np.clip(float(crowd),.20,1.) if crowd and np.isfinite(crowd) else 1.
    inj=0.
    if inject:
        p,b,d,a=inject
        inj=a*np.mean([np.clip((.5-abs(delta(t+v*STEP,p,b))/d)/.16,0.,1.)for v in [-.375,-.125,.125,.375]],axis=0)
    length=int(np.clip(9*d0*180,91,451))|1
    def chan(arr,dil):
        raw=center(arr)/dil-inj
        x=np.bincount(ix,weights=raw*n*.25)/np.maximum(.25,weight)
        return clean(x,ma,length)
    pc,pn=chan(f,1.)
    sc,sn=chan(s,crowd)
    if channel=='pdc':y,sd=pc,pn
    elif channel=='sap':y,sd=sc,sn
    else:
        # Avoid completely transferring a cotrending spike or a pointing ramp.
        # Both signs receive identical treatment.
        diff=pc-sc
        blend=.55*pc+.45*sc
        amp=np.maximum(np.abs(blend)-.43*np.maximum(abs(diff)-1.35*max(pn,sn),0.),0.)
        y=np.sign(blend)*amp
        sd=max(10.,mad(np.diff(y)[ma[:-1]&ma[1:]])/np.sqrt(2.))
    y*=ma
    sig=max(sd,mad(y[ma]))
    y=np.clip(y,-max(7.5*sd,3*sig),max(7.5*sd,3*sig))*np.minimum(weight,1.)
    # Zero-pad so the two boundaries do not share a template. Estimate the
    # broad component with bounded smoothing and downweight spectral lines.
    N=next_fast_len(len(y)+960,real=True)
    F=rfft(y,N)
    power=(np.abs(F)/sd)**2/max(weight.sum(),1.)
    broad=uniform_filter1d(np.minimum(power,14.),size=29,mode='reflect')
    narrow=uniform_filter1d(power,size=5,mode='reflect')
    lines=maximum_filter1d(power,size=3,mode='reflect')*.16
    spec=np.maximum.reduce([np.full_like(power,.90),broad,narrow*.52,lines])
    # Baseline removal and downweighting timescales longer than ~6 durations.
    freq=np.arange(len(F))/(N*STEP)
    inv=(1.-np.exp(-(freq*d0*5.6)**2))/spec
    return dict(m=m,t=times,w=weight,sd=sd,N=N,G=F*inv,inv=inv,
        g=np.arange(np.ceil(times[0]/DT),np.floor(times[-1]/DT)+.1)*DT)
def matched(parts,d):
    rows=[]
    for rec in parts:
        w=rec['w'];n=len(w);N=rec['N'];sd=rec['sd']
        size=max(3,int(d*.5+.5)|1)
        cc=np.clip(smooth(w,size),0.,1.)
        wing=max(5,int(size*2.5))
        a=np.r_[0.,np.cumsum(w)]
        j=np.arange(n)
        def win(lo,hi):return a[(j+hi).clip(0,n)]-a[(j+lo).clip(0,n)]
        ok=(cc>=.64)&(win(-wing,-size//2)>.76*size)&(win((size+1)//2,wing)>.76*size)
        if sum(ok)<110:continue
        # A unit-depth transit, with numerical cadence integration.
        j=np.arange(-size,size+1)
        h=np.mean([np.clip((.5-abs(j+v)/(d*.5*1.16))/.145,0.,1.)for v in [-.375,-.125,.125,.375]],axis=0)
        H=rfft(np.r_[h[size:],np.zeros(N-len(h)),h[:size]],N).real
        numer=-irfft(rec['G']*H,N)[:n]
        gain=(2*(H**2@rec['inv'])-H[0]**2*rec['inv'][0]-(H[-1]**2*rec['inv'][-1] if N%2==0 else 0))/N
        if gain<1.e-5:continue
        zz=numer/(np.sqrt(gain)*sd)
        zz-=np.median(zz[ok])
        # Calibrate with the observed spread at all usable centers per sector.
        scale=max(.87,mad(zz[ok]))
        z=zz/scale
        inv=np.sqrt(gain)/(sd*scale)
        g=rec['g']
        pos=(g-rec['t'][0])/STEP
        l=np.floor(pos).astype(int).clip(0,n-2)
        use=ok[l]&ok[l+1]
        l=l[use]
        alpha=pos[use]-l
        v=(1-alpha)*z[l]+alpha*z[l+1]
        cov=(1-alpha)*cc[l]+alpha*cc[l+1]
        rows.append(np.column_stack((g[use],v,inv*cov,cov,np.full(len(l),rec['m']['SECTOR']))))
    return np.vstack(rows) if rows else np.empty((0,5))
def make_all(r,data,channel='blend',mask=(),inject=None):
    return [q for q in (make_part(*x,r.td/24,mask=mask,inject=inject,channel=channel)for x in data)if q]
def scan_white(r,data,channel='blend',mask=(),inject=None,nmax=8,nsmax=48):
    parts=make_all(r,data,channel,mask,inject)
    if not parts:return pd.DataFrame()
    tab=[]
    widths=sorted(set(max(5,round((frac*r.td/24/DT-1)*.5)*2+1)for frac in [.40,.61,.86,1.16,1.5]))
    for d in widths:
        lo=max(r.hzmin,r.prg*(d*DT*24/r.td/1.32)**3)
        hi=min(r.hzmax,r.prg*(d*DT*24/r.td/.325)**3)
        if hi<lo:continue
        A=matched(parts,d)
        for sign in (1,-1):
            x=scan(A,d,lo,hi,sign,nsmax=nsmax)
            if not len(x):continue
            for group in [x[x[:,8]==2],x[x[:,8]>=3]]:
                for rec in thin(group,nmax*2):tab.append([sign]+list(rec))
    if not len(tab):return pd.DataFrame()
    a=np.asarray(tab);rows=[]
    for sign in (1,-1):
        w=a[a[:,0]==sign,1:]
        for typ,sub in [('multi',w[w[:,8]>=3]),('two',w[w[:,8]==2])]:
            for j,v in enumerate(thin(sub,nmax)):
                rows.append([int(r.tic),sign,typ,j+1]+list(v))
    df=pd.DataFrame(rows,columns=['tic','sign','kind','rank']+KE)
    df['rp']=np.sqrt(df.depth*1e-6)*109.076*r.rad
    df['dr']=df.D*24/(r.td*(df.P/r.prg)**(1/3))
    df['flux']=r.lum/((df.P/365.256)**(4/3)*r.mass**(2/3))
    return df
def quick(tics):
    targets=stars();kernel()
    for t in tics:
        st=time.monotonic();r=next(targets[targets.tic==t].itertuples())
        data=list(unpack(t))
        mask=CONTROL_MASK.get(t,[])
        z=scan_white(r,data,mask=mask,nsmax=42)
        print(t,round(time.monotonic()-st,3),'msk',len(mask),'rows',len(z),flush=True)
        if len(z):
            print(z[(z['rank']==1)&((z.kind=='multi')|(z.z>=7))]['sign kind P D depth z drop chi nev n2 sectors score'.split()].round(5).to_string(index=False),flush=True)
if __name__=='__main__':quick(list(map(int,sys.argv[1:])) or list(stars().tic.iloc[:7]))
