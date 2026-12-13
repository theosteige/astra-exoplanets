"""Inspect physical transit shapes at candidate periods on native cadences.

Computed after screening. Use for triage, not independent replication.
A genuine narrow transit should persist with local backgrounds and have
in-transit power beyond the smooth harmonics outside the primary events.
"""
from vet import *
from scipy.linalg import lstsq
from scipy.stats import norm
from scipy.ndimage import median_filter
SOUT=R/'short_check';SOUT.mkdir(exist_ok=True)
def weighted(XX,y,w):
    X=np.stack(XX,axis=1);a=np.sqrt(w)
    b=np.linalg.lstsq(X*a[:,None],y*a,rcond=1.e-9)[0]
    return y-X@b,b
def folded(t,y,w,p,e,d,sec,harmonics=4):
    # Smooth baseline on the scale of several durations. Fit a robust periodic
    # model only on data at least one full duration away from the transit.
    phase=delta(t,p,e)/p;x=phase*2.*np.pi
    trend=np.clip(12.*d,.32,1.8)
    n=round(720.*trend)
    from scipy.ndimage import uniform_filter1d as box
    def base(v):return box(box(v,n,mode='constant'),n,mode='constant')
    keep=(abs(phase)>.82*d/p)
    weight=w*keep
    for _ in range(3):
        bw=base(weight)
        b=base(weight*y)/np.maximum(bw,1.e-12)
        dy=(y-b)
        z=dy/(max(mad(dy[keep]),2.e-5)*5.)
        weight=w*keep*np.clip(1.-z*z,0.,1.)**2
    w=np.where(bw>w*.16,w,0.)
    dy=np.clip(dy,-.35,.35)
    scatter=mad(dy[keep&(w>0)])
    if scatter<.00001 or not np.isfinite(scatter):return
    dy=np.clip(dy,-6.*scatter,5.*scatter)
    X=[np.ones(len(x))]
    for k in range(1,harmonics+1):X.extend([np.cos(k*x),np.sin(k*x)])
    resid,coef=weighted(X,dy,w*keep)
    sigma=mad(np.diff(dy))/np.sqrt(2.)
    ww=w/w.max()/max(sigma,scatter*.6)**2
    test_y=np.where(w>0,resid,0.)
    return pd.DataFrame(dict(t=t,ph=phase,cy=np.rint((t-e)/p).astype(int),x=phase*p/d,y=dy,f=test_y,
        s=sec,w=ww)),dict(s=sec,rms=scatter*1.e6,amp=np.hypot(*coef[1:3])*1.e6,amp2=np.hypot(*coef[3:5])*1.e6,
        model=-np.sum(coef[1::2])*1.e6)
def data(tic,p,e,d,typ='pdc',harmonics=4):
    fs=[];rows=[]
    for f in sorted((CURVE/str(tic)).glob('*.npz')):
        s=int(f.stem)
        with np.load(f)as a:
            t=a['TIME'];z=a['PDCSAP_FLUX'if typ=='pdc'else'SAP_FLUX'].astype('d');q=a['QUALITY']
        ok=(q==0)&np.isfinite(t+z)&(z>0)
        if ok.sum()<300:continue
        if typ!='pdc':
            frac=json.loads(f.with_suffix('.json').read_text())['CROWDSAP']
        else:frac=1.
        med=np.median(z[ok])
        t=np.interp(np.arange(len(t)),np.where(ok)[0],t[ok])
        y=np.where(ok,(z/med-1.)/frac,0.)
        w=ok.astype(float)
        if d/p>.16:continue
        v=folded(t,y,w,p,e,d,s,harmonics)
        if v:
            a,b=v;fs.append(a[a.w>0]);rows.append(b)
    if not fs:return
    return pd.concat(fs,ignore_index=True),pd.DataFrame(rows)
def trapezoid(x):
    return np.clip((.57-abs(x))/.17,0.,1.)
def local(z,key='y',wide=1.40,bg=.64):
    x=z.x.values;y=z[key].values;w=z.w.values
    g=trapezoid(x)
    # Linear WLS baseline separately for every event, on all points
    # in the local region outside a small guard band next to contact.
    use=(abs(x)<=wide)&((abs(x)<.57)|(abs(x)>bg))
    ix=np.unique(z.cy,return_inverse=True)[1]
    def sums(b):return np.bincount(ix,weights=w*use*b)
    a=sums(1);b=sums(x);c=sums(x*x)
    A=sums(g);B=sums(g*x);D=sums(y);E=sums(y*x)
    j=a*c-b*b
    valid=(j>1.e-6)&(A>0.)&(sums(x< -bg)>A*.14)&(sums(x>bg)>A*.14)
    j=np.where(valid,j,1.)
    v=sums(g*g)-(c*A*A-2*b*A*B+a*B*B)/j
    u=-sums(y*g)+(c*A*D-b*(A*E+B*D)+a*B*E)/j
    keep=valid&(v>.01)
    s=z.groupby('cy',sort=True).s.first()
    h=pd.DataFrame(dict(cy=s.index.values[keep],s=s.values[keep],score=u[keep]/np.sqrt(v[keep]),w=v[keep],q=u[keep]))
    if not len(h):return {},h
    def ls(t):return sum(t.q)/np.sqrt(max(1.,sum(t.w)))
    z0=ls(h);depth=sum(h.q)/sum(h.w);dres=h.score-depth*np.sqrt(h.w)
    sig=max(1.,mad(dres.values)) if len(h)>10 else 1.
    score=z0/sig
    metric=dict(z=score,dep=depth*1.e6,se=1.e6*sig/np.sqrt(sum(h.w)),scatter=sig,ne=len(h),nsec=h.s.nunique(),
        eodd=ls(h[h.cy%2==1]),eeven=ls(h[h.cy%2==0]),maxz=h.score.max(),minz=h.score.min(),worst=min(ls(h[h.s!=s]) for s in h.s.unique()))
    return metric,h
def analyze(tic,p,e,d,typ,label):
    v=data(tic,p,e,d,typ)
    if v is None:return
    z,q=v;out=dict(tic=tic,p=p,epoch=e,dur_hr=d*24,typ=typ,label=label)
    for k in ['rms','amp','amp2','model']:out[k]=q[k].median()
    for key,a,name in [('y',1.4,'raw'),('y',1.05,'sharp'),('y',2.2,'wide'),('f',1.4,'harm')]:
        m,h=local(z,key,wide=a,bg=.66)
        out.update({name+'_'+k:v for k,v in m.items()})
        if name=='raw':
            h.to_csv(SOUT/f'{tic}_{label}_{typ}_events.csv',index=False)
    nb=120
    z['ix']=np.rint(z.x*20.).astype(int)
    h=z[z.ix.abs()<=nb].copy()
    h['y']=h.w*h.y;h['f']=h.w*h.f
    y=h.groupby('ix')[['y','f','w']].sum()
    y['x']=y.index/20.
    y['err']=1.e6/np.sqrt(y.w)
    for k in ['y','f']:y[k]=1.e6*y[k]/y.w
    y.to_csv(SOUT/f'{tic}_{label}_{typ}_profile.csv',index=False)
    return out
def run(ts,tag):
    a=pd.read_parquet('results/main_metrics.parquet')
    rows=[]
    for x in ts:
        t,*p=x.split(':');t=int(t)
        v=a[(a.tic==t)&(a.sign>0)]
        if not len(v):v=pd.read_csv(R/'periods'/'main'/f'{t}.csv').query('sign==1')
        if p:r=v.iloc[np.argmin(abs(v.period-float(p[0])))]
        elif 'rating'in v:r=v.loc[v.rating.idxmax()]
        else:r=v.iloc[0]
        for typ in ['pdc','sap']:
            q=analyze(t,r.period,r.t0,r.dur,typ,p[0]if p else 'top')
            if q:rows.append(q)
        print(t,round(r.period,5),flush=True)
    tab=pd.DataFrame(rows)
    tab.to_csv(SOUT/f'{tag}.csv',index=False)
    print(tab[tab.typ=='pdc'][['tic','p','dur_hr','amp','model','raw_z','sharp_z','harm_z','raw_ne','raw_worst','raw_dep']].round(2).to_string(index=False))
if __name__=='__main__':run(sys.argv[2:],sys.argv[1])

