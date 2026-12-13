"""Independent extractions with one cadence stream per sector.
The flux unit is ppm of the brighter member, using a fixed spatial operator
calibrated outside the transit. Free zero and slope in each transit window.
"""
from tic197_location import *
from tic197_fast import fast,fastpath
from hip_auxlikelihood import fixed,basis,robust
EX=OUT/'flux';EX.mkdir(exist_ok=True)
def optimal(s,ap='opt'):
    a=data(s);d=a.d;r=ref0(s)
    x0=a.t-a.tc
    ii=np.where((abs(x0)<2.)&np.isfinite(a.t)&(d['QUALITY']==0))[0]
    x=x0[ii]
    f=d['FLUX'][ii].astype('d').reshape(len(ii),-1)
    sig=d['FLUX_ERR'][ii].astype('d').reshape(len(ii),-1)
    good=np.isfinite(f+sig).all(1)
    ii=ii[good];x=x[good];f=f[good];sig=sig[good]
    oot=abs(x)>.107
    dx=np.hypot(r.x,r.y)
    h=dx<4.1
    sky=np.c_[np.ones(h.sum()),r.x[h],r.y[h]]
    q=r.prfs[0]+r.resid/r.fm[:2].sum();b=r.prfs[1]+r.resid/r.fm[:2].sum()
    if ap in ['sum','small','spoc','large','center','edge','other']:
        if ap=='spoc'and s in CYC:w=(d['mask'].astype('i8').ravel()&2)>0
        elif ap=='other':w=np.hypot(r.x-r.cat.x[1]+r.cat.x[0],r.y-r.cat.y[1]+r.cat.y[0])<1.40
        else:w=dx<dict(sum=1.97,small=1.35,large=2.55,center=1.,edge=2.21).get(ap,1.97)
        if ap=='edge':w&=dx>1.
        w=w.astype('d')
        far=(dx>3.35)&(dx<5.7)&((r.fm@r.prfs)<np.percentile(r.fm@r.prfs,55.))
        col=np.c_[np.ones(len(dx)),r.x,r.y]
        assert far.sum()>10
        if s not in CYC or ap!='spoc':
            w[far]=-np.linalg.pinv(col[far]).T@(col.T@w)
        w/=w@q
    else:
        if ap=='pure':q=r.prfs[0];b=r.prfs[1]
        H=f[oot][:,h]
        # Learn variability and motion, at fixed spatial weights. Never feed
        # the transit itself into the covariance.
        xx=x[oot]
        base=np.c_[np.ones(len(xx)),xx,xx**2]
        delta=H-base@np.linalg.lstsq(base,H,rcond=None)[0]
        med=np.median(sig[oot][:,h]**2,axis=0)
        adj=np.sqrt(np.mean(delta**2/med,axis=1))
        cut=adj<np.quantile(adj,.98)
        C=np.cov(delta[cut].T)
        if ap=='diff':
            diff=np.diff(delta,axis=0)
            C=np.cov(diff[((np.diff(xx)<1.1*a.exp)&cut[1:]&cut[:-1])].T)*.5
        if ap=='flat':C=np.diag(med)
        # A small ridge in photon-noise units
        W=pinvh(.78*C+.22*np.diag(med))
        if ap=='nullB':sky=np.column_stack([sky,b[h]])
        W-=W@sky@np.linalg.solve(sky.T@W@sky,sky.T@W)
        w=np.zeros_like(q);w[h]=W@q[h];w/=w@q
    scale=w*(1.e6/r.fm[0])
    y=f@scale
    y=y-np.median(y[oot])
    er=np.sqrt((sig**2)@(scale**2))
    # Photon uncertainties are often inadequate, allow later rescaling.
    return a.t[ii],y,er,a.exp,(w@b)*r.fm[1]/r.fm[0],w
@lru_cache(4)
def skydata(row):
    return pd.DataFrame(json.loads((DATA/'sky'/f'tess{row}.json').read_text())['columns'])
def lc(s,ap):
    if ap=='main':ap='pdc' if s in CYC else 'opt'
    if ap in ('rapid','fastsap'):
        if s not in [105,106]:return lc(s,'main')
    if ap in ('pdc','sap','rapid','fastsap','near'):
        if s in CYC:
            if s==1 and ap=='near':return lc(1,'pdc')
            target=TIC if ap!='near' else NEAR
            src=fast(s) if ap in ('rapid','fastsap') else local(target,s)
            inf=fastpath(s) if ap in ('rapid','fastsap') else cache(target,s)
            meta=json.loads(inf.with_suffix('.json').read_text())
            a='PDCSAP_FLUX' if ap in ('pdc','rapid')else 'SAP_FLUX'
            t,f,e=[src[key] for key in ['TIME',a,a+'_ERR']]
            exp=float(meta['TIMEDEL'])
            ok=(src['QUALITY']==0)&np.isfinite(t+f+e)&(e>0)&(f>0)
            m=np.median(f[ok&(abs(t-(E+ALL[s]*P))<.65)])
            frac=1. if a=='PDCSAP_FLUX'else meta['CROWDSAP']
            if ap=='near':frac=1.-frac
            r=ref0(s)
            return t[ok],(f[ok]/m-1.)*(1.e6/frac),(e[ok]/m)*(1.e6/frac),exp,((1.-frac)/frac if ap=='near'else r.fm[1]/r.fm[0]),None
        return lc(s,'opt')
    if ap.startswith('qlp'):
        if s in CYC:return lc(s,'pdc')
        q=qlp(TIC,s)
        f=q['SAP_FLUX']if ap=='qlpsap'else q.get('DET_FLUX',q.get('KSPSAP_FLUX'))
        t=q['TIME'];ok=(q['QUALITY']==0)&np.isfinite(f+t)&(f>0)
        f=f[ok];t=t[ok];out=abs(t-(E+ALL[s]*P))<.65
        if sum(out)<12:out=np.ones(len(f),bool)
        z=1. if 'full' in ap else .68
        y=(f/np.median(f[out])-1.)*1.e6/z;e=robust(np.diff(y[out]))/np.sqrt(2.)
        return t,y,np.full_like(t,e),1./(144. if s==28 else 432.),.43,None
    if ap.startswith('sky'):
        row=int(ap[-1]);a=skydata(row);j=a[(a.sector==s)&(a.quality==0)&a.valid&a.detected].sort_values('btjd')
        t=j.btjd.to_numpy()
        if len(t)<30:return
        exp=np.median(np.diff(t))
        y=(j.flux.to_numpy()/j.flux.median()-1.)*1.e6/.68;e=robust(np.diff(y))/np.sqrt(2.)
        return t,y,np.full_like(t,e),exp,.43,None
    return optimal(s,ap)
def seg(s,ap,span=.65):
    r=lc(s,ap)
    if r is None:return
    t,y,e,exp,ratio,w=r
    x=t-T0-PR*ALL[s]
    ok=(abs(x)<span)&np.isfinite(y+e+t)&(e>0)
    if ok.sum()<16 or min(abs(x[ok]))>.05:return
    # No nonlinear clipping, no in-transit rejection.
    t=t[ok];y=y[ok];e=e[ok];x=x[ok]
    assert np.all(np.diff(t)>0.)
    out=abs(x)>.108
    adj=robust(np.diff(y[out]))/np.sqrt(2.)/np.median(e[out])
    y-=np.median(y[out])
    return SimpleNamespace(n=len(t),t=t,cy=ALL[s],x=x,sec=s,ap=ap,exptime=exp,y=y,s2=e**2,ratio=ratio,
         adj=adj,w=w,oot=out,inside=abs(t-E-P*ALL[s])<.5*D)
def series(ap='main',span=.65,members=SECS):
    arr=[seg(s,ap,span)for s in members]
    assert all(arr),(ap,[s for s,z in zip(members,arr) if z is None])
    def vec(name):return np.concatenate([getattr(s,name) for s in arr])
    x=vec('x')
    return SimpleNamespace(P0=PR,E0=T0,s=arr,x=x,cy=np.concatenate([np.full(s.n,s.cy)for s in arr]),
           y=vec('y'),s2=vec('s2'),X=np.c_[np.ones(len(x)),x],sec=list(members))
AP=['pdc','sap','rapid','fastsap','opt','sum','spoc','small','large','pure','diff','flat','near','other','center','edge','nullB','sky0','sky1','qlp','qlpsap']
def tests(aps=AP):
    rows=[]
    for ap in aps:
        for s in SECS:
            if (s not in CYC and ap in ('sap','pdc','rapid','fastsap','near'))or (s in CYC and ap.startswith('qlp'))or (s==1 and ap in ('rapid','fastsap','near')):continue
            a=seg(s,ap)
            if a is None:
                print('no',ap,s);continue
            if a.w is not None:
                np.save(EX/f'{ap}_{s}_weights.npy',a.w)
            e=np.sqrt(a.s2)*max(.85,a.adj)
            x=a.t-E-P*a.cy;g=template(x,D,a.exptime)
            for order in [1,2]:
                r=fixed(a.t,a.y,basis(a.t,order),e,g,ref=1800.)
                rows.append(dict(ap=ap,sec=s,order=order,n=a.n,tin=sum(a.inside),exposure=a.exptime*86400.,ratio=a.ratio,reported=np.median(np.sqrt(a.s2)),adj=a.adj,**r))
        v=pd.DataFrame([w for w in rows if w['ap']==ap and w['order']==1])
        if len(v):print(ap,[(int(r.sec),int(round(r.depth)),int(round(.5*(r.lo+r.hi))),round(r.delta,2)) for r in v.itertuples()],flush=True)
    pd.DataFrame(rows).to_csv(EX/'aperture_summary.csv',index=False)
if __name__=='__main__':tests(sys.argv[1:]or AP)
