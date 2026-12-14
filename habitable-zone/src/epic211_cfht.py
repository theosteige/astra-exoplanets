"""CFHT two-frame local PSF test. Use complementary folds per star.

Coordinates are detector columns, rows. Sky vectors are east, north at
the epoch of exposure. Both original frames must show the feature with
the same sign. This is a forward injection in detector counts. Every
primary parameter in the linearized model is analytically refit for
every injection by the Frisch-Waugh-Lovell projection.
"""
from epic211_psf import *
PHI=np.arange(0,360,5.)
SEP=np.r_[.35,np.arange(8,25)/20.,1.3,1.4,1.5]
CON=np.arange(0.,7.51,.25)
STD=lambda v,axis=0:1.4826*np.median(abs(v-np.median(v,axis=axis,keepdims=True)),axis=axis)
def field(n):
    p=cfht(n);m=json.loads((RESULT/f'{n}.json').read_bytes())
    assert m['sha256']==sha(p)
    image,h=stats(p)
    wcs=3600*np.array([[h['CD1_1'],h['CD1_2']],[h['CD2_1'],h['CD2_2']]])
    cat=pd.read_csv(RESULT/'comparison.csv');cat=cat[cat.exp==n].set_index('id')
    sub=[];center=[]
    for r in cat.itertuples():
        a=image[r.y-15:r.y+16,r.x-15:r.x+16]-r.bg
        sub.append(a)
        center.append(shift(a/r.count,(-r.dy,-r.dx),order=5,mode='constant'))
    return cat,np.stack(sub),np.stack(center),wcs
def template(data,k,skip=-2):
    cat,_,cen,wcs=data
    z=cat.loc[k]
    r=cat[(cat.fold>=0)&(cat.fold!=z.fold)&(cat.fold!=skip)]
    assert k not in r.index and not r.target.any()
    a=cen[r.index]
    m=np.median(a,axis=0)
    # Clamp outliers in the training stars only. No selection on target
    # residuals, no subtraction of an azimuthal profile from the target.
    scatter=STD(a)
    d=np.hypot(z.x-r.x,z.y-r.y)
    w=np.sqrt(r['count'].to_numpy())/(1.+(d.to_numpy()/1400.)**2)
    clip_width=2.8*np.maximum(scatter,.00005)
    model=m+np.average(np.clip(a-m,-clip_width,clip_width),axis=0,weights=w)
    model=np.where(RAD<13.,model,0.)
    model/=model[RAD<=7.].sum()
    return model,scatter
def grid():
    return np.repeat(SEP,len(PHI)),np.tile(PHI,len(SEP))
def bank(psf,z,cd,pas,rr):
    dx,dy=np.linalg.solve(cd,np.stack([np.sin(np.radians(pas))*rr,np.cos(np.radians(pas))*rr]))
    xi=X[GOOD][None,:]-z.dx-dx[:,None]+15.
    yi=Y[GOOD][None,:]-z.dy-dy[:,None]+15.
    pix=map_coordinates(psf,[yi,xi],mode='constant',order=3)
    return pix
def fitfield(data,k,skip=-2,shape=True,light=False):
    cat,sub,centers,cd=data
    z=cat.loc[k]
    img=sub[k][GOOD]
    p,scat=template(data,k,skip)
    base=shift(p,(z.dy,z.dx),order=5,mode='constant')
    center=base[GOOD]
    f=z['count']
    err=np.clip(shift(scat,(z.dy,z.dx),order=1)[GOOD],0.,None)
    # Shot noise plus measured local sky noise and a brightness-dependent
    # floor for mismatch. Fitted width/ellipticity absorb the leading terms.
    sky=STD(sub[k][RAD>=12])
    variance=sky**2+np.maximum(f*center,0.)/1.6047+(0.010*np.maximum(f*center,0.))**2
    if not light:variance+=np.minimum((f*err)**2,(.05*f*np.maximum(center,0.)+12.)**2)
    inv=1/np.sqrt(variance)
    x,y=X[GOOD],Y[GOOD]
    G=[center,np.ones(len(x)),x,y]
    for pair in [(0,1),(1,0)]+([(2,0),(1,1),(0,2)] if shape else []):
        G.append(gaussian_filter(base,.55,order=pair)[GOOD])
    G=np.stack(G,axis=1)*inv[:,None]
    Q,_=np.linalg.qr(G,mode='reduced')
    rr,pa=grid()
    zt=bank(p,z,cd,pa,rr)*inv
    pr=zt-(zt@Q)@Q.T
    w=(pr*pr).sum(axis=1)
    A=pr@(img*inv)
    res=img*inv-Q@(Q.T@(img*inv))
    return dict(k=k,pr=pr,w=w,A=A,f=f,inv=inv,chi=float(res@res/(len(img)-G.shape[1])),res=res,sky=sky,
        c=zt,z=z,cd=cd,center=center,img=img,Q=Q)
def divide(a,b):return a/np.sqrt(np.clip(b,1.e-20,None))
def measure(pair):
    z=np.stack([divide(p['A'],p['w'])for p in pair])
    a=sum(p['A']*p['f']for p in pair)
    b=sum(p['w']*p['f']**2 for p in pair)
    return z,divide(a,b),a/b
def checks():
    data=[field(n)for n in (955441,955442)]
    cat=data[0][0];rr,pa=grid()
    rows=[];allmap=[]
    for k in cat.index:
        target=cat.loc[k].target
        for name,skip,shape,light in [('full',-2,True,False),('limited',-2,False,False),('photon',-2,True,True)]+([]if not target else [(f'except{j}',j,True,False)for j in range(3)]):
            ps=[fitfield(a,k,skip,shape,light)for a in data]
            z,y,q=measure(ps)
            for lower in (.35,.5,.6,.8,1.):
                for sign in [1,-1]:
                    now=sign*y
                    valid=(rr>=lower)&(np.min(sign*z,axis=0)>=5.)
                    i=np.argmax(np.where(rr>=lower,now,-np.inf))
                    j=np.argmax(np.where(valid,now,-np.inf))
                    rows.append(dict(id=k,case=name,sign=sign,minimum=lower,peak=now[i],sep=rr[i],pa=pa[i],
                         z1=sign*z[0,i],z2=sign*z[1,i],limit=now[j]if valid.any()else 0.,
                         sep_limit=rr[j]if valid.any()else np.nan,pa_limit=pa[j]if valid.any()else np.nan,
                         ratio=q[i],chi1=ps[0]['chi'],chi2=ps[1]['chi']))
            if target:allmap.append(pd.DataFrame(dict(case=name,sep=rr,pa=pa,z=y,z1=z[0],z2=z[1],ratio=q)))
    t=pd.DataFrame(rows).merge(cat[['count','width','fold','target']],left_on='id',right_index=True)
    t.to_csv(RESULT/'field_tests.csv',index=False,float_format='%.8g')
    pd.concat(allmap,ignore_index=True).to_csv(RESULT/'target_scores.csv.gz',compression={'method':'gzip','mtime':0},index=False,float_format='%.9g')
    print(t[(t.case=='full')&(t.minimum==.5)].groupby(['target','sign']).agg(n=('peak','size'),median=('peak','median'),peak=('peak','max'),top=('limit','max')).round(3))
    print(t[(t.target)&(t.minimum==.5)&(t.sign==1)][['case','peak','sep','pa','z1','z2','limit','chi1','chi2']].round(3).to_string(index=False))
def trials():
    data=[field(n)for n in (955441,955442)]
    cat=data[0][0];rr,pa=grid();k=int(cat[cat.target].index[0])
    # Draw a different reference from around the field. Fold exclusions
    # ensure the injecting PSF is absent from the search template.
    cases=[]
    for j in range(3):
        group=cat[cat.fold==j].nlargest(3,'count')
        for i in group.index:cases.append((f'fold{j}_star{i}',j,i,True))
    cases.extend([('mean',-2,-1,True),('no_width',-2,-1,False)])
    out=[]
    for label,skip,idx,shape in cases:
        ps=[fitfield(a,k,skip,shape)for a in data]
        for cons in (True,False):
            rng=np.random.default_rng(211904757)
            for sign in (1,-1):
                buffers=[]
                for p,d in zip(ps,data):
                    if idx<0:signal=template(d,k)[0]
                    else:
                        star=d[2][idx].copy()
                        signal=np.where(RAD<7.,star,0.)
                        signal/=signal.sum()
                    injected=bank(signal,p['z'],p['cd'],pa+2.5,rr)
                    # Linear weighted least squares is exact for these fixed
                    # basis functions and for both signs of the added signal.
                    # Refitting the centroid derivatives, scale, sky gradients
                    # and optional seeing terms is equivalent to projection.
                    a=(p['pr']*injected*p['inv']).sum(axis=1)
                    b=p['pr']@(p['center']*p['inv'])
                    var=(p['pr']**2*injected.clip(0.)*p['inv']**2).sum(axis=1)/1.6047
                    amps=[]
                    for dm in CON:
                        q=10**(-.4*dm)
                        f=p['f']*q/(1+q*cons)
                        delta=f*(a-cons*b)
                        sig=np.sqrt(f*var)
                        y=sign*p['A']+delta+rng.normal(size=len(a))*sig
                        amps.append(y)
                    buffers.append(np.stack(amps,axis=0))
                z=[divide(a,p['w'])for a,p in zip(buffers,ps)]
                joint=divide(sum(a*p['f']for a,p in zip(buffers,ps)),sum(p['f']**2*p['w']for p in ps))
                low=np.minimum(*z)
                det=(joint>=12.)&(low>=5.)
                high=(joint>=20.)&(low>=7.)
                for i,r in enumerate(SEP):
                    j=rr==r
                    for h,dm in enumerate(CON):
                        out.append(dict(case=label,constant_light=cons,sign=sign,sep=r,delta_i=dm,n=j.sum(),
                             hits=det[h,j].sum(),strict=high[h,j].sum(),min=joint[h,j].min(),low=low[h,j].min()))
        print('injected',label,len(out),flush=True)
    t=pd.DataFrame(out)
    t.to_csv(RESULT/'injections.csv.gz',index=False,float_format='%.8g',compression={'method':'gzip','mtime':0})
    t=t[t.sign==1]
    tab=t.groupby(['sep','delta_i']).agg(n=('n','sum'),hits=('hits','sum'),strict=('strict','sum'),worst=('strict','min'),min=('min','min')).reset_index()
    tab['rate']=tab.hits/tab.n
    tab['rate_strict']=tab.strict/tab.n
    tab['worst_strict']=tab.worst/len(PHI)
    tab.to_csv(RESULT/'contrast.csv',index=False,float_format='%.8g')
    print(tab[tab.worst_strict>.9].groupby('sep').delta_i.max().to_string())
if __name__=='__main__':
    if sys.argv[1]=='check':checks()
    if sys.argv[1]=='trials':trials()
