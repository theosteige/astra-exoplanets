"""Exploratory PRF difference-image fits on already searched sector images only.

Centroid, apparent depth and comparison-star fits are diagnostics on dependent
photons. They are not a localization certificate, independent evidence or a
formal inference under spatially correlated residuals.
"""
from photometry import *
from model import model
from scipy.optimize import least_squares
from types import SimpleNamespace
D=Path('scenes')
Y,X=np.indices((9,9),dtype='d').reshape(2,81)
SKY=np.column_stack([np.ones(81),(X-4)/4,(Y-4)/4])
def scat(x):
    return 1.4826022185*np.median(np.abs(x-np.median(x,axis=0)),axis=0)
def gaia(base,g,rec,r):
    """Return propagated sky offsets. Missing colors get an explicit rough proxy."""
    tab=pd.read_csv(base/'dr4_field.csv',dtype={'source_id':str})
    for col in ('pmra','pmdec'):tab[col]=tab[col].fillna(0.)
    delta=rec['obs_year']-tab.ref_epoch
    east=(tab.ra-rec['ra'])*3600*np.cos(np.deg2rad(rec['dec']))+delta*tab.pmra/1e3
    north=(tab.dec-rec['dec'])*3600+delta*tab.pmdec/1e3
    sep=np.hypot(east,north)
    color=(tab.phot_bp_mean_mag-tab.phot_rp_mean_mag).clip(-.2,4.8)
    t=tab.phot_g_mean_mag+(-.00522555*color**3+.0891337*color**2-.633923*color+.0324473).fillna(-.5)
    tab=tab.assign(east=east,north=north,sep=sep,T=t.fillna(21.),hascolor=color.notna())
    tab=tab.sort_values('sep').reset_index(drop=True)
    assert tab.iloc[0].sep<1.5 and tab.iloc[0].source_id==str(g),(g,tab.iloc[0].source_id,tab.iloc[0].sep)
    tab.loc[0,'T']=r.tmag
    return tab
def trapezoid(x,d,dt,ing):
    h=d/2.;u=ing*d
    def I(t):
        v=abs(t)
        return np.sign(t)*np.where(v<=h-u,v,h-u/2.-.5*np.maximum(0.,h-v)**2/u)
    return (I(x+.5*dt)-I(x-.5*dt))/dt
def difference(t,fl,dt,center,d,ing,sgn=1):
    l,r=np.searchsorted(t,center+np.array([-1.,1.])*3.45*d/24.)
    x=(t[l:r]-center)*24.
    if len(x)<9 or min(sum(x<-.6*d),sum(x>.6*d))<2 or (abs(x)<.75*d).sum()<.45*d/24/dt:return
    h=trapezoid(x,d,dt*24,ing)
    u=x-x.mean();h-=h.mean()+(u@h)/(u@u)*u
    b=h@h
    if b<=0:return
    vec=-sgn*(h@fl[l:r])/b
    return b,vec
def projector(basis,std):
    """Whiten and remove affine sky. Last axis is always the pixel axis."""
    u=(basis/std[:,None]).T
    q,_=np.linalg.qr(u.T)
    def project(x):
        x=x/std
        return x-(x@q)@q.T
    return project
def fit_scene(f,x,y,tab,matrix,shape):
    ref=np.median(f,axis=0)
    noise=scat(np.diff(f,axis=0))/sqrt(2)
    noise=np.maximum(noise,np.median(noise)*.5)
    n=len(tab)
    xy=np.array([x,y])+tab[['east','north']].to_numpy()@matrix
    inside=(xy.min(axis=1)>=-1.5)&(xy.max(axis=1)<=9.5)
    indices=np.where(inside&((tab['T'].values<=18.7)|(tab.sep.values<9.)))[0]
    indices=np.array([0]+list(sorted(indices[indices!=0],key=lambda j:tab['T'].iloc[j])[:31]))
    # TESS magnitude zero-point is used only as a weak static regularizer.
    prior=10**((20.44-tab['T'].values[indices])/2.5)
    scale=np.maximum(.45*prior,4.)
    ss=np.maximum(noise,.018*np.maximum(ref-np.percentile(ref,10.),0.))
    def design(dx,dy):
        pos=xy[indices]+np.array([dx,dy])
        return np.column_stack([shape(X[:,None]-pos[:,0],Y[:,None]-pos[:,1]),SKY])
    def linear(dx,dy):
        A=design(dx,dy)
        rows=np.column_stack([np.diag(1./scale),np.zeros((len(prior),3))])
        M=np.vstack([A/ss[:,None],rows]);b=np.r_[ref/ss,prior/scale]
        s=np.linalg.lstsq(M,b,rcond=1e-7)[0]
        return s,M@s-b,A
    def residual(q):return np.r_[linear(*q)[1],np.asarray(q)/.12]
    opt=least_squares(residual,[0.,0.],bounds=(-.48,.48),max_nfev=30,ftol=1e-6)
    shift=opt.x;static,resid,A=linear(*shift)
    anchor=xy[0]+shift
    # Aperture-independent check. Fixed scene components with variable sky.
    M=A/noise[:,None]
    q=np.linalg.pinv(M,rcond=.002)[0]/noise
    ts=f@q
    frac=float(np.median(ts))
    if frac>0:
        rel=1.-ts/frac
        raw=(rel,white(rel))
    else:raw=None
    out=dict(n_gaia=n,modeled=len(indices),sources=[dict(g=tab.source_id.iloc[j],T=float(tab['T'].iloc[j]),color=bool(tab.hascolor.iloc[j]),east=tab.east.iloc[j],north=tab.north.iloc[j],sep=tab.sep.iloc[j],expect=prior[k],fit=static[k])for k,j in enumerate(indices)],
             dx=shift[0],dy=shift[1],x=anchor[0],y=anchor[1],cond=np.linalg.cond(M),scatter=scat(resid[:81]),sky=static[-3],target_median=frac,
             fitted=static[0],estimate=prior[0],dark=int((static[:-3]<0.).sum()),noise_med=float(np.median(noise)))
    return out,raw,noise
def sector(row,r,meta,data,tab,trial,points):
    shape,prfs=model(row)
    t=data['time'];dt=float(data['dt']);mat=data['matrix']
    flux=data['flux'];ok=(data['quality']==0)&np.isfinite(t)&np.isfinite(flux).all(axis=(1,2))
    t=t[ok];f=flux[ok].reshape(len(t),81).astype('d');x,y=float(data['x']),float(data['y'])
    sc,ts,noise=fit_scene(f,x,y,tab,mat,shape)
    sc.update(prf=prfs,sec=row.sec,role=row.role_code,nsample=len(t),science=meta['science_sha256'])
    if ts:ts=(row.sec,t,ts[0],dt,ts[1])
    # Fixed point predictions in the sky frame.
    loc=points@mat+np.array([sc['x'],sc['y']])
    P=shape(X[None,:]-loc[:,0,None],Y[None,:]-loc[:,1,None])
    ep,p,d,ing,sgn=[trial[k]for k in ['epoch','period','dur','ing','sign']]
    # Scale the pixel variance against independent off-transit differences in this visit.
    off=[]
    for c in np.linspace(t[0],t[-1],220):
        if abs((c-ep+.5*p)%p-.5*p)<4.*d/24:continue
        trialoff=difference(t,f,dt,c,d,ing,sgn)
        if trialoff:off.append(trialoff[1]*sqrt(trialoff[0]))
    if len(off)>=24:
        noise=np.maximum(noise,scat(off))
    pr=projector(SKY,noise)
    W=pr(P);inv=(W*W).sum(1)
    sc.update(off=len(off),noise_corr=np.median(noise))
    seed=np.zeros((len(points),2));events=[]
    for k in range(math.ceil((t[0]-ep)/p),math.floor((t[-1]-ep)/p)+1):
        tc=ep+k*p
        hit=difference(t,f,dt,tc,d,ing,sgn)
        if not hit:continue
        b,v=hit
        add=np.column_stack([W@pr(v),inv])*b
        seed+=add
        zp=add[:,0]/np.sqrt(np.maximum(1e-15,add[:,1]));j=int(np.argmax(zp))
        events.append(dict(sec=row.sec,cycle=k,tc=tc,z=zp[0],ep_rate=add[0,0]/add[0,1],free=zp[j],east=points[j,0],north=points[j,1],b=b,difference=v.tolist()))
    # Shifted control projections pool sky and instrument residuals.
    zoff=pr(np.array(off))@W[0]/np.sqrt(inv[0])if len(off)else np.array([])
    sc.update(control_mad=scat(zoff)if len(off)else None,control_99=np.percentile(zoff,99)if len(off)else None,events=events)
    sc['target_z']=seed[0,0]/np.sqrt(max(1.e-15,seed[0,1]))
    return seed,ts,sc
def fit(idx,ii,work,roles):
    g=list(work)[idx-1];r,ls=work[g]
    q=saved(g,'checks');a=q['tests'][ii];tic=q['metrics']['tic']
    base=Path('priority')/str(tic)
    assert (base/'dr4_field.csv').exists()
    good=roles[(roles.survey_id==idx)&(roles.role_code!='R')]
    sel=[];photos=[];sumarr=None;skyguess=None;subs=[]
    for s,cam,h,k in ls:
        fn=C/f'{g}_{s}.npz'
        if not fn.exists():continue
        rec=read(fn.with_suffix('.json'))
        assert rec['role']==k and rec['s']==s and rec['split']==SPLIT and sha(fn)==rec['sha256']
        row=next(good[good.sec==s].itertuples())
        assert row.role_code==k and row.cam==cam and row.ccd==h
        tab=gaia(base,g,rec,r)
        if skyguess is None:
            subset=tab[(tab.sep<=50.)|((tab.sep<=110.)&(tab['T']<=r.tmag+2.))].copy()
            skyguess=subset[['source_id','east','north','sep','T','hascolor']].to_dict('records')
            z=np.arange(-45.,45.01,3.)
            pts=np.vstack([np.zeros((1,2)),subset[['east','north']].to_numpy()[1:],np.array(list(product(z,z)))])
            sumarr=np.zeros((len(pts),2))
            anchor=tab.iloc[0].to_dict()
        with np.load(fn)as f:
            seed,ts,sc=sector(row,r,rec,f,tab,a,pts)
        if ts:photos.append(ts)
        sel.append(sc);sumarr+=seed;subs.append(seed)
        print('scene',idx,s,round(sc['x'],2),round(sc['y'],2),'prior',round(sc['estimate'],1),'fit',round(sc['fitted'],1),'linear',round(sc['target_median'],1),'cond',round(sc['cond'],1),'events',len(sc['events']),'z',round(sc['target_z'],2),'off',round(sc['control_mad'] or 0.,2),flush=True)
    if sumarr is None:return
    def positions(arr):
        den=np.maximum(1.e-15,arr[:,1]);flux=arr[:,0]/den;z=arr[:,0]/np.sqrt(den);best=int(np.argmax(z))
        def point(j):
            return dict(east=pts[j,0],north=pts[j,1],z=z[j],rate=flux[j],err=1./np.sqrt(den[j]),delta_chi=max(0.,z[best])**2-max(0.,z[j])**2)
        return dict(target=point(0),best=point(best),catalog=[dict(**s,fit=point(j))for j,s in enumerate(skyguess)])
    outcome=positions(sumarr)
    out=outcome['target'];j=outcome['best']
    phot=fixed(photos,a['epoch'],a['period'],a['dur'],ing=a['ing'],sgn=a['sign'],nphase=1024) if photos else {}
    print('PRF',idx,tic,'depth',round(1.e6*out['rate']/sel[0]['estimate']),'z',round(out['z'],3),'peak',round(j['z'],3),'offset',round(j['east'],2),round(j['north'],2),'delta_chi',round(out['delta_chi'],2),'deblend',round(phot.get('depth',0)*1.e6),round(phot.get('adjusted',0),2),flush=True)
    for j in range(1,min(4,len(skyguess))):
        p=outcome['catalog'][j];print('neighbor',p['source_id'],round(p['sep'],1),round(p['T'],2),'z',round(p['fit']['z'],2),'req %',round(100*p['fit']['rate']/10**(.4*(20.44-p['T'])),2),flush=True)
    checks=[dict(excluding=sc['sec'],**{k:v for k,v in positions(sumarr-a0).items()if k!='catalog'})for sc,a0 in zip(sel,subs)]
    info=dict(survey_id=idx,tic=tic,trial=ii,split=SPLIT,source_id=g,sector=sel,photometry=phot,jackknife=checks,results=outcome,dr4_field_sha256=sha(base/'dr4_field.csv'),clock={k:a[k]for k in ['epoch','period','dur','ing','sign']})
    D.mkdir(exist_ok=True);dump(info,D/f'{g}_{ii}.json.gz')
if __name__=='__main__':
    w=jobs();roles=pd.read_csv('roles.csv.gz')
    for key in sys.argv[1:]:fit(*map(int,key.split('.')),w,roles)
