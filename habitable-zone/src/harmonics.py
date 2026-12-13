"""Test shorter periods on the same discovery cadences, excluding the proposed events."""
from find import *
from scipy.fft import rfft,next_fast_len
from scipy.ndimage import gaussian_filter1d
def periodogram(t,f):
    # Descriptive only. Rounded grid for speed. No time statistics inferred from these peaks.
    ix=np.round((t-t[0])*180).astype(int)
    y=(f/np.median(f)-1)*1e6
    sd=max(5.,mad(np.diff(y))*.707)
    base=max(sd,mad(y))
    y=np.clip(y,-5*base,5*base)
    n=next_fast_len(4*(ix[-1]+1))
    b=np.bincount(ix,weights=y-y.mean())
    a=abs(rfft(b,n=n))*2./len(y)
    freq=np.arange(len(a))*180/n
    c=find_peaks(a)[0];c=c[(freq[c]>.082)&(freq[c]<28.)]
    j=c[np.argsort(-a[c])[:10]]
    return 1/freq[j],a[j],sd
def extra_events(parts,p,t0,d,sign=1,nm=400,which='pdc'):
    out=[]
    h=int(np.clip(p/(d*3.2),1,nm))
    if h<2:return {}
    q=np.arange(2,h+1,dtype=float)
    P=p/q
    num=np.zeros(len(q));den=num.copy();cnt=num.copy();amps=[];rot=[]
    for m,t,f,s,n in parts:
        if len(t)<150:continue
        y=f if which=='pdc'else s
        periods,a,sd=periodogram(t,y)
        if len(a):
            rot.append((m['SECTOR'],periods[0],a[0]/sd,p/periods[0]))
            amps.extend([(p/v,aa/sd) for v,aa in zip(periods,a) if v<p*.67 and aa>.22*sd])
        g=grid([(m,t,f,s,n)],which)
        if not g:continue
        k=max(5,int(round((d/DT-1)/2))*2+1)
        A=boxes(g,k)
        if not len(A):continue
        u=A[:,0]
        l=np.ceil((u.min()-t0)/P).astype(int)
        r=np.floor((u.max()-t0)/P).astype(int)
        length=(r-l+1).clip(0)
        if not length.sum():continue
        ids=np.repeat(np.arange(len(q)),length)
        cycles=np.arange(len(ids))+(l-length.cumsum()+length)[ids]
        outside=(cycles%q[ids])!=0
        ids=ids[outside];cycles=cycles[outside]
        sample=t0+cycles*P[ids]
        j=np.searchsorted(u,sample-.5*DT)
        j=np.clip(j,0,len(u)-1)
        use=(abs(u[j]-sample)<.58*DT)
        ids=ids[use];j=j[use]
        if not len(j):continue
        w=A[j,2];z=np.clip(A[j,1]*sign,-6.,6.)
        num+=np.bincount(ids,weights=z*w,minlength=len(q))
        den+=np.bincount(ids,weights=w*w,minlength=len(q))
        cnt+=np.bincount(ids,minlength=len(q))
    z=np.divide(num,np.sqrt(den),out=np.zeros_like(num),where=(den>0)&(cnt>=2))
    j=np.argmax(z)
    arr=np.array(amps).reshape((-1,2))
    ratios=arr[:,0]
    relevant=(abs(ratios-np.round(ratios))<np.clip(ratios*.0015,.012,.08))
    aa=arr[relevant]
    rot_p=float(np.median([r[1]for r in rot]))if rot else 0.
    ii=np.argmax(aa[:,1])if len(aa)else None
    return dict(extra_z=z[j],extra_p=P[j],div=int(q[j]),additional=int(cnt[j]),
            extra_depth=num[j]/den[j]if den[j]>0 else 0.,rot_n=int(len(aa)),
            strongest_period=rot_p,ratio=aa[ii,0] if len(aa) else 0.,
            amp=aa[ii,1] if len(aa) else 0.,allrot=rot)
if __name__=='__main__':
    x=pd.read_csv(OUT/'review.csv',dtype={'reserve':str})
    if len(sys.argv)>1:
        x=x[(x.sign==1)&x.tic.isin(list(map(int,sys.argv[1:])))].drop_duplicates('tic')
    else:x=x[x.sign==1].drop_duplicates('tic').head(36)
    for r in x.itertuples():
        v=extra_events(list(unpack(r.tic)),r.P,r.T,r.D,r.sign)
        print(r.tic,round(r.P,4),{k:round(float(u),3) for k,u in v.items() if k!='allrot'},flush=True)
