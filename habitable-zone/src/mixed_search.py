"""Shared timing search for TGLC, QLP, TESS-SPOC and two-minute discovery series.

Build an approximate inverse-noise filter per visit on its native cadence grid.
Integrate the filtered residuals over trapezoids at 4-minute centers. The scale
is calibrated empirically for each duration and visit. All aliases must later
be checked on the actual exposure times, with the aperture flux kept separate.
"""
from whiten import *
import hybrid_ffi as hf
from multiprocessing import get_context
BOTH=Path('hybrid_scan')
def prepare(m,t,pc,sc,exp,d0,mask=(),inject=None):
    if len(t)<220:return
    base=int(m.get('step',480))
    step=400 if base==200 else base
    cad=step/86400.
    if len(mask):
        for p,b,dh in mask:
            exp=np.where(abs(delta(t,p,b))<dh/24*.85,0.,exp)
    ix=np.rint((t-t[0])/cad).astype('i')
    if ix.max()>21000 or ix.max()<200:return
    w=np.bincount(ix,weights=exp/step)
    good=w>.42
    if sum(good)<180 or sum(good[1:]&good[:-1])<100:return
    ref=np.median(t-ix*cad)
    times=ref+np.arange(len(w))*cad
    crowd=m.get('CROWDSAP')
    crowd=np.clip(crowd,.2,1.)if crowd is not None and np.isfinite(crowd)else 1.
    inj=0.
    if inject:
        period,b,d,a=inject
        inj=a*np.mean([np.clip((.5-abs(delta(t+v*cad,period,b))/d)/.16,0.,1.)for v in [-.375,-.125,.125,.375]],axis=0)
    length=int(np.clip(9*d0,.48,2.55)/cad)|1
    def channel(f,dil):
        y=(center(f)/dil-inj)
        val=np.bincount(ix,weights=y*exp/step)/np.maximum(w,.2)
        return clean(val,good,length)
    p,pn=channel(pc,1.);s,sn=channel(sc,crowd)
    if not np.isfinite(sn)or sn>2.75*pn:
        y,sd=p,pn
    else:
        if m.get('kind')=='tglc':
            frac=np.clip(1/(1+(pn/sn)**2),.23,.77)
        else:frac=np.clip(1/(1+(pn/sn)**2)+.07,.5,.88)
        mean=p*frac+s*(1-frac)
        y=np.sign(mean)*np.maximum(abs(mean)-.40*np.maximum(abs(p-s)-1.5*max(pn,sn),0),0.)
        sd=max(5.,mad(np.diff(y)[good[1:]&good[:-1]])/np.sqrt(2.))
    if not np.isfinite(sd):return
    cap=max(8*sd,3.5*mad(y[good]))
    wt=np.clip(w,0.,1.)
    y=np.clip(y,-cap,cap)*wt
    N=next_fast_len(len(y)+int(3./cad),real=True)
    F=rfft(y,N)
    power=(abs(F)/sd)**2/max(1.,wt.sum())
    broad=uniform_filter1d(np.minimum(power,12.),size=25,mode='reflect')
    narrow=uniform_filter1d(power,size=5,mode='reflect')
    spike=maximum_filter1d(power,size=3,mode='reflect')
    spec=np.maximum.reduce([np.full_like(power,.92),broad,.52*narrow,.16*spike])
    freq=np.arange(len(F))/(N*cad)
    inv=(1.-np.exp(-(freq*5.8*d0)**2))/spec
    fy=irfft(F*inv,N)[:len(y)]
    # Integrate linearly within each finite rectangular exposure.
    edges=times[0]+(np.arange(len(w)+1)-.5)*cad
    grid=np.arange(np.ceil(edges[0]/DT),np.floor(edges[-1]/DT)+.1)*DT
    vals=np.interp(grid,edges,np.r_[0,np.cumsum(fy)])
    wc=np.interp(grid,edges,np.r_[0,np.cumsum(wt)])
    return dict(m=m,start=grid[0],dt=cad,grid=grid,vc=vals,wc=wc,acf=irfft(inv,N),sd=sd)
def window(a,j):
    left=np.arange(len(a))-j
    return a[(left+2*j).clip(0,len(a)-1)]-a[left.clip(0)]
def one_filter(u,d):
    w=u['wc'];y=u['vc'];g=u['grid'];dt=u['dt']
    half=max(2,round(.5*d));wide=max(3,round(.595*d));narrow=max(2,round(.398*d))
    j=np.arange(len(g));width=2*half*DT/dt
    cover=np.clip(window(w,half)/width,0.,1.)
    wing=round(2.3*d)
    left=w[(j-wide).clip(0)]-w[(j-wing).clip(0)]
    right=w[(j+wing).clip(0,len(w)-1)]-w[(j+wide).clip(0,len(w)-1)]
    ok=(cover>=.615)&(left>=max(.71*width,1.0))&(right>=max(.71*width,1.0))
    if sum(ok)<55:return
    num=-(.25*window(y,wide)+.50*window(y,half)+.25*window(y,narrow))[ok]
    # Unit-depth injection response at bin center, plus phase-averaging at long cadence.
    i=np.arange(-int(np.ceil(d*DT/dt))-1,int(np.ceil(d*DT/dt))+2)
    acf=u['acf'][abs(i[:,None]-i)]
    gains=[];var=[]
    for offset in ([0.]if width>6 else [-.375,-.125,.125,.375]):
        def weights(k):
            return np.minimum(1.,np.maximum(0.,np.minimum(i+.5-offset,k*DT/dt)-np.maximum(i-.5-offset,-k*DT/dt)))
        h=.25*weights(wide)+.5*weights(half)+.25*weights(narrow)
        gains.append(h@(acf@h));var.append(h@h)
    gain=max(1.e-5,np.mean(gains))
    noise=max(.75*gain**.5*u['sd'],mad(num))
    norm=1/noise
    z=(num-np.median(num))*norm
    z*=np.sqrt(cover[ok])
    A=np.column_stack([g[ok],z,norm*gain*np.sqrt(cover[ok]),cover[ok],np.full(sum(ok),u['m']['SECTOR'])])
    return A
def discover(r,data,nmax=8,nsmax=39,mask=(),inject=None):
    parts=[a for a in (prepare(*chunk,r.td/24.,mask,inject)for chunk in data)if a]
    if not parts:return pd.DataFrame()
    tab=[]
    widths=sorted(set(max(6,int(round((q*r.td/24/DT)*.5))*2)for q in [.43,.625,.86,1.125,1.46]))
    for d in widths:
        lo=max(r.hzmin,r.prg*(d*DT*24/r.td/1.32)**3)
        hi=min(r.hzmax,r.prg*(d*DT*24/r.td/.36)**3)
        if hi<lo:continue
        aa=[x for x in (one_filter(u,d)for u in parts)if x is not None]
        if not aa:continue
        A=np.vstack(aa)
        for sign in (1,-1):
            x=scan(A,d,lo,hi,sign,nsmax=nsmax)
            if not len(x):continue
            for group in [x[x[:,8]==2],x[x[:,8]>=3]]:
                for item in thin(group,nmax*2):tab.append([sign]+list(item))
    if not tab:return pd.DataFrame()
    a=np.asarray(tab);rows=[]
    for sign in (1,-1):
        w=a[a[:,0]==sign,1:]
        for typ,sub in [('multi',w[w[:,8]>=3]),('two',w[w[:,8]==2])]:
            for j,x in enumerate(thin(sub,nmax)):
                rows.append([int(r.tic),sign,typ,j+1]+list(x))
    df=pd.DataFrame(rows,columns=['tic','sign','kind','rank']+KE)
    df['rp']=np.sqrt(df.depth*1.e-6)*109.076*r.rad
    df['dr']=df.D*24/(r.td*(df.P/r.prg)**(1/3))
    df['flux']=r.lum/((df.P/365.256)**(4/3)*r.mass**(2/3))
    return df
def records(r):
    data=[]
    if r.group!='single':
        d=list(unpack(r.tic))
        train=set(map(int,r.sectors.split()))-set(map(int,r.reserve.split()))
        if {int(m['SECTOR'])for m,*_ in d}!=train:raise ValueError('two-minute roles')
        data.extend((m,t,p,s,n*120.)for m,t,p,s,n in d)
    if getattr(r,'nf',0)>0:
        alt=list(hf.load(r.tic))
        auth=set(map(int,r.ffi_train.split()))
        for m,*_ in alt:
            if m['SECTOR']not in auth:raise ValueError('FFI roles')
        data.extend(alt)
    data.sort(key=lambda v:v[0]['SECTOR'])
    assert len(data)==len(set(m['SECTOR']for m,*_ in data))
    return data
def batch_row(r):
    tic=int(r.tic);p=BOTH/f'{tic}.csv.gz'
    if p.exists():return (tic,0,0,0)
    data=records(r)
    st=time.monotonic()
    df=discover(r,data)
    if not len(df):df=pd.DataFrame(columns=['tic','sign','kind','rank']+KE+['rp','dr','flux'])
    df['sources']=hashlib.sha256('\n'.join(m['sha256']for m,*_ in data).encode()).hexdigest()
    df['nvisit']=len(data)
    save(p,gzip.compress(df.to_csv(index=False,float_format='%.11g').encode(),compresslevel=4,mtime=0))
    return tic,len(data),len(df),time.monotonic()-st
def batch(nt=1,lim=None):
    BOTH.mkdir(exist_ok=True)
    t,_=hf.check_inputs()
    known=set(int(p.stem)for p in HERE.glob('*.npz'))
    ff=set(int(p.stem)for p in hf.FF.glob('*.npz'))
    done=set(int(p.name.split('.')[0])for p in BOTH.glob('*.csv.gz'))
    w=t[(t.nf>0)&t.tic.isin(ff)&((t.group=='single')|t.tic.isin(known))&~t.tic.isin(done)]
    if lim:w=w.iloc[:lim]
    print('to scan',len(w),'fullframes',len(ff),'two-minute',len(known),flush=True)
    if not len(w):return
    kernel();start=time.monotonic()
    if nt<=1:it=map(batch_row,w.itertuples(index=False))
    else:
        p=get_context('fork').Pool(nt)
        it=p.imap_unordered(batch_row,[SimpleNamespace(**q)for q in w.to_dict('records')])
    for i,(tic,ndata,sz,dt)in enumerate(it,1):
        if i%30==0 or i<8 or i==len(w):print(i,tic,ndata,sz,round(dt,2),round(time.monotonic()-start,2),flush=True)
    if nt>1:p.close();p.join()
def calibration():
    from recovery import ACTUAL,evaluate,epochs
    s=stars();out=[]
    for r in s[s.group=='control'].itertuples():
        m=CONTROL_MASK.get(r.tic,[])
        d=records(r)
        z=discover(r,d,mask=m)
        name,p,e,dh=ACTUAL[r.tic]
        v=evaluate(z,p,e,dh/24.,1,epochs(d,p,e,dh/24.))
        out.append(dict(tic=r.tic,name=name,masked=len(m),**v))
        print(name,v['rank'],round(v['period_ratio'],4),round(v['peak_z'],2),len(d),flush=True)
    pd.DataFrame(out).to_csv(SRC.parent/'reports'/'discovery'/'mixed_controls.csv',index=False)
if __name__=='__main__':
    if sys.argv[1]=='test':calibration()
    else:
        for it in range(int(sys.argv[3])if len(sys.argv)>3 else 1):batch(int(sys.argv[1]),int(sys.argv[2]))
