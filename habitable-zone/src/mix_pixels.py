"""Signed difference images in a mixed-cadence field.

All transits use the sealed clock. These are same-exposure localization
diagnostics, with separate off-phase estimates of spatial noise.
"""
from mix_blind import *
from ext_tess_pixels import response,propagate
from astropy.wcs import WCS
from scipy.optimize import least_squares,minimize
from scipy.linalg import block_diag
from mixed_review import shape
from concurrent.futures import ThreadPoolExecutor
PIX=Path('mixed_pixels')
def acquire(v):
    tic=v['tic'];a,h,root=check(tic);assert v in a['jobs']
    sec=v['sector'];p=PIX/str(tic)/f'{sec}.fits';m=p.with_suffix('.json')
    if p.is_file() and m.is_file():
        meta=json.loads(m.read_bytes())
        assert meta['seal']==h and meta['start']>a['utc'] and sha(p)==meta['sha256']
        return meta
    start=now();assert start>a['utc']
    url=v['pixels'];r=session().get(url,timeout=(20,165));r.raise_for_status()
    if r.content[:2]!=b'PK':raise ValueError(str(r.content[:160]))
    with zipfile.ZipFile(io.BytesIO(r.content))as z:
        nm,=z.namelist();buf=z.read(nm)
    meta=dict(tic=tic,sector=sec,url=url,seal=h,role=v['role'],start=start,end=now(),name=nm,bytes=len(buf),sha256=digest(buf))
    with fits.open(io.BytesIO(buf),memmap=False)as f:
        u=f[0].header;t=f[1].header
        assert all(int(u[k.upper()])==v[k] for k in ('sector','camera','ccd'))
        assert t['TIMESYS']=='TDB'and t['BJDREFI']==2457000 and t.get('BJDREFF',0.)==0.
        assert abs(t['TIMEPIXR']-.5)<.001
        assert f[1].data['FLUX'].shape[1:]==(15,15)
        meta['data']={k:digest(np.asarray(f[1].data[k]).tobytes())for k in ['TIME','TIMECORR','QUALITY','FLUX','FLUX_ERR','CADENCENO']}
        meta['cadence']=t['TIMEDEL']
        wcs=WCS(f[2].header,naxis=2)
        x,y=map(float,wcs.world_to_pixel_values(v['ra'],v['dec']))
        assert max(abs(x-7),abs(y-7))<1.65
        meta.update(x=x,y=y)
    save(p,buf);save(m,(json.dumps(meta,indent=2)+'\n').encode())
    return meta
def obtain(tic):
    a,h,dir=check(tic);D=dir/'pixels';D.mkdir(exist_ok=True)
    def collect(v):
        k=v['sector']
        out={}
        try:
            meta=acquire(v);out['cut']=meta
            print('TESSCut',k,meta['bytes'],flush=True)
        except Exception as e:print('cutout failure',k,str(e)[:200],flush=True)
        try:
            _,idx=response(v);out['models']=idx
            print('PRF',k,'OK',flush=True)
        except Exception as e:print('PRF failure',k,str(e)[:200],flush=True)
        return str(k),out
    with ThreadPoolExecutor(3)as pool:data=dict(pool.map(collect,a['jobs']))
    ok=all(len(x)==2 for x in data.values());print('complete',ok,flush=True)
    if ok:dump(D/'inputs.json',data)
    else:save(PIX/str(tic)/'partial.json',json.dumps(data,indent=2).encode())
if __name__=='__main__' and sys.argv[1]=='retrieve':obtain(int(sys.argv[2]))
def madn(x,axis=0):
    return 1.4826022*np.nanmedian(abs(x-np.nanmedian(x,axis=axis,keepdims=True)),axis=axis)
def offsets(tic,mid,wcs):
    q=pd.read_csv(Path('refs/fields')/str(tic)/'gaia.csv',dtype={'Source':str})
    q=q.rename(columns={'Source':'source_id','RA_ICRS':'ra','DE_ICRS':'dec','pmRA':'pmra','pmDE':'pmdec'})
    q['ref_epoch']=2016.
    ra,dec=propagate(q,mid);x,y=wcs.world_to_pixel_values(ra,dec)
    color=(q.BPmag-q.RPmag).fillna(1.75).clip(-.1,4.7)
    q['tm']=q.Gmag.fillna(26.)+.0324473-.633923*color+.0891337*color**2-.00522555*color**3
    q['x']=x;q['y']=y;q['dra']=(ra-ra[0])*3600.*np.cos(np.radians(dec[0]));q['dde']=(dec-dec[0])*3600.
    q['sep']=np.hypot(q.dra,q.dde);q['px']=np.hypot(x-x[0],y-y[0])
    assert q.iloc[0].source_id==str(roster()[tic].source_id)
    q.at[0,'tm']=roster()[tic].tmag
    return q.sort_values('tm')
def materialize(v):
    tic=v['tic'];a,h,root=check(tic);assert v in a['jobs'];sec=v['sector']
    p=PIX/str(tic)/f'{sec}.fits';m=p.with_suffix('.json')
    meta=json.loads(m.read_bytes());assert meta['seal']==h and meta['start']>a['utc'] and sha(p)==meta['sha256']
    with fits.open(p,memmap=False)as f:
        wcs=WCS(f[2].header,naxis=2);k=f[1].data
        tic_t=np.asarray(k['TIME'],float)
        t=addtime(tic_t,np.asarray(k['TIMECORR'],float),v['ra'],v['dec'])
        y=np.asarray(k['FLUX']);b=np.isfinite(t)&(k['QUALITY']==0)
        b&=np.isfinite(y).sum(axis=(1,2))>=218
        return t[b],y[b].astype('f'),float(meta['cadence']),wcs
def scene(v):
    sec=v['sector'];tic=v['tic'];t,pix,exp,w=materialize(v)
    q=offsets(tic,v['midpoint'],w)
    model,prfs=response(v)
    a0=q.loc[0];yj,xj=np.indices((15,15),dtype=float)
    mask=(np.mean(np.isfinite(pix),axis=0)>.99)&(np.hypot(xj-a0.x,yj-a0.y)<6.8)
    x=xj[mask];y=yj[mask]
    arr=pix[:,mask];valid=np.isfinite(arr).all(axis=1);arr=arr[valid];t=t[valid]
    assert len(t)>300
    ref=np.median(arr,axis=0)
    dx=x-a0.x;dy=y-a0.y;z=np.column_stack([np.ones_like(x),dx,dy,dx*dx,dy*dy,dx*dy])
    wn=madn(np.diff(arr,axis=0)[np.diff(t)<1.6*exp])*.707107
    wn=np.maximum(wn,np.median(wn)*.7)
    f=q[(q.px<10.)&(q.tm<a0.tm+7.2)]
    def at(a,b):return model(x-a,y-b)
    # Use all neighbors in the median scene with a broad catalogue prior.
    fnom=10**(.4*(20.44-f.tm.to_numpy()))
    def scene_fit(d,output=False):
        A=model(x[:,None]-f.x.to_numpy()-d[0],y[:,None]-f.y.to_numpy()-d[1])
        A=np.column_stack([A*fnom,z])
        U=A/wn[:,None]
        H=U.T@U;V=U.T@(ref/wn)
        # The relative floor keeps bright stars influential in the astrometry.
        sig=np.clip(1.5/np.sqrt(fnom/2000.),.22,1.5)
        H[np.diag_indices_from(H)]+=np.r_[1/sig**2,np.zeros(6)]
        V[:len(f)]+=1/sig**2
        b=np.linalg.solve(H,V)
        if output:return A@b,b[:len(f)]*fnom
        return np.r_[(A@b-ref)/wn,(b[:len(f)]-1)/sig,d/.16]
    fit=least_squares(scene_fit,[0.,0.],bounds=(-.45,.45),loss='soft_l1',f_scale=1.5)
    shift=fit.x;fitref,rates=scene_fit(shift,True)
    a,b=shift;X=a0.x+a;Y=a0.y+b
    def dual(xi,yi):
        st=np.array([xi,yi]);H=np.array(w.pixel_scale_matrix)*3600
        return H@st
    J=3600*np.array(w.pixel_scale_matrix)
    def tpl(east,north):
        i,j=np.linalg.solve(J,[east,north]);return at(X+i,Y+j)
    assert np.max(abs(dual(1.,0.)))<25
    print('scene',sec,len(t),len(f),np.round(shift,3).tolist(),'rate',round(rates[list(f.index).index(0)],1),'residual',round(madn((fitref-ref)/wn),2),flush=True)
    sky=z[:,:3]
    return SimpleNamespace(sec=sec,tic=tic,raw=arr,dx=dx,dy=dy,t=t,sky=sky,wn=wn,exp=exp,shift=shift,cat=q,stars=f,template=tpl,
             target_rate=float(rates[list(f.index).index(0)]),angle=J,role=v['role'])
def epoch_image(sc,tc,h,ing,degree=1):
    tau=h/24.
    sl=slice(*np.searchsorted(sc.t,[tc-tau*3.15,tc+tau*3.15]))
    x=(sc.t[sl]-tc)/tau
    if len(x)<10 or min(sum(x<-.67),sum(x>.67))<3:return
    u=shape(x,sc.exp/tau,ing)
    if np.sum(u)*sc.exp/tau<.52:return
    obs=sc.raw[sl].astype(float)
    B=np.vander(x,degree+1,increasing=True)
    bg=np.median((obs-np.median(obs,axis=0))/sc.wn,axis=1)
    outside=abs(x)>.72
    beta=np.linalg.lstsq(B[outside],bg[outside],rcond=None)[0]
    res=bg-B@beta
    r=np.maximum(2.0,madn(res[outside]))
    W=np.where(outside,np.clip(1.-(res/(5.5*r))**2,0.,1.)**2,1.)
    b=np.linalg.lstsq(B.T@(W[:,None]*B),B.T@(u*W),rcond=None)[0]
    g=(u-B@b)*W
    if g@u<=.05:return
    g/=-(g@u)
    return g@obs, np.linalg.norm(g)
def extract(sc,pred,degree=1):
    b,p,h,ing,sg=(pred[k]for k in ['btjd','period','hours','ingress','sign'])
    hits=[]
    for j in range(math.ceil((sc.t[0]-b-.5*h/24.)/p),math.floor((sc.t[-1]-b+.5*h/24.)/p)+1):
        x=epoch_image(sc,b+p*j,h,ing,degree)
        if x:hits.append((j,b+p*j,*x))
    if not hits:return []
    arr=[]
    for t in np.linspace(sc.t[0],sc.t[-1],317):
        if abs((t-b+p*.5)%p-p*.5)<h/24.*3.3:continue
        v=epoch_image(sc,t,h,ing,degree)
        if v:arr.append(v[0]/v[1])
    if len(arr)<55:return []
    W=sc.wn
    # Remove spatially smooth sky separately from each difference.
    S=sc.sky/W[:,None];U=np.linalg.qr(S)[0]
    R=np.eye(len(W))-U@U.T
    C=(np.array(arr)/W)@R
    med=np.median(C,axis=0)
    D=C-med;scales=np.maximum(.7,madn(D))
    sig=np.sqrt(np.mean((D/scales)**2,axis=1))
    ok=sig<np.median(sig)+max(.55,4*madn(sig))
    V=np.cov(np.clip(D[ok],-5*scales,5*scales).T)
    inv=np.linalg.inv(.73*V+.27*np.diag(np.maximum(1.,scales)**2))
    root=np.linalg.cholesky(inv)
    A=(R@root)/W[:,None]
    noise=D@root
    p0=sc.template(0.,0.)@A
    scatter=max(.85,madn(noise@p0/np.linalg.norm(p0)))
    out=[]
    for j,tc,img,f in hits:
        z=sg*(img@A/f-med@root)/scatter
        out.append(SimpleNamespace(sc=sc,tc=tc,j=j,y=z,A=A/(f*scatter),null=noise/scatter,noise=scatter,rms=np.mean(z*z)**.5))
    return out
def test_source(events,xy):
    num=[];den=[];cross=[]
    for ev in events:
        v=ev.sc.template(*xy)@ev.A
        num.append(v@ev.y);den.append(v@v)
    num=np.asarray(num);den=np.asarray(den)
    # Electron rates refer to the same stellar flux, modulo small detector corrections.
    return np.sum(num)/np.sqrt(np.sum(den)),np.sum(num)/np.sum(den),1./np.sqrt(np.sum(den)),num/np.sqrt(den)
def profile(events,grid=None):
    if grid is None:grid=np.arange(-62.,63.,6.)
    Z=np.array([(test_source(events,(i,j))[0],i,j)for i in grid for j in grid])
    pos=Z[np.argmax(Z[:,0]),1:]
    fun=lambda x:-test_source(events,x)[0]
    z=minimize(fun,pos,method='Nelder-Mead',options={'xatol':.025})
    return z.x,-z.fun
def locate(frames,pred,degree=1):
    events=[ev for frame in frames for ev in extract(frame,pred,degree)]
    if not events:return
    z,amp,err,sn=test_source(events,(0.,0.));xy,best=profile(events)
    print(pred['tag'],degree,'zero',np.round([z,amp,err],3),'peak',np.round(xy,3),round(best,2),flush=True)
    rec=[]
    for v,s in zip(events,sn):
        t=v.sc
        q,an,en,_=test_source([v],(0.,0.))
        val,_,_,_=test_source([v],xy)
        r=dict(sector=t.sec,role=t.role,cycle=v.j,tc=v.tc,z_target=q,amplitude=an,error=en,z_peak_position=val,
               target_scene_rate=t.target_rate,noise=v.noise,rms=v.rms,shift=t.shift.tolist())
        rec.append(r)
        print(t.sec,v.j,'target vs peak',round(s,2),round(val,2),'rms',round(v.rms,2),flush=True)
    q=frames[0].cat
    nb=q.loc[0].tm;env=q[(q.sep<78)&(q.tm<nb+7.75)]
    rivals=[]
    for u in env.itertuples():
        zn,a,b,_=test_source(events,[u.dra,u.dde])
        rivals.append(dict(source=u.source_id,east=u.dra,north=u.dde,sep=u.sep,approx_T=u.tm,flux=a,uncertainty=b,z=zn))
    rivals.sort(key=lambda x:-x['z'])
    print('closest templates',[(v['source'],round(v['sep'],2),round(v['approx_T'],2),round(v['z'],2))for v in rivals[:4]],flush=True)
    return dict(label=pred['tag'],degree=degree,center_z=z,flux=amp,error=err,peak_east=xy[0],peak_north=xy[1],peak_z=best,per_event=rec,templates=rivals)
def spatial(tic):
    a,h,folder=check(tic)
    frames=[scene(v)for v in a['jobs']]
    out=[locate(frames,pred,d)for d in [1,2]for pred in a['predictions']]
    dump(folder/'pixels/localization.json',out)
if __name__=='__main__'and sys.argv[1]=='locate':spatial(int(sys.argv[2]))
