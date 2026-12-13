"""Empirical G-star matching using other ESPRESSO spectra as stellar references.
Checks whether stationary companions are supported without the Keck library.
No trials factor or FPP is assigned to any of these descriptive diagnostics.
"""
import pandas as pd,numpy as np,time,json,sys
from hip_twin_data import ROOT
from hip_spec_static import OUTPUT,C,VO,hp,band_project,statsrows,ST,inrange,LINES,ATM
from hip_blends import TEMPLDIR,simbad,PROXIES,normflux
from hip_specvel import arrays,fits
from scipy.ndimage import gaussian_filter1d,maximum_filter1d
from scipy.interpolate import CubicSpline
from scipy.signal import correlate
from pathlib import Path
from functools import lru_cache
D=OUTPUT/'twins'
D.mkdir(exist_ok=True)
def rectified(w,f,e,valid,v,grid):
    good=(f>0.)&(e>0.)&np.isfinite(f+e)&valid
    xx=np.arange(len(f))
    f=np.interp(xx,xx[good],f[good])
    idx=np.interp(grid*np.exp(v/C),w,xx)
    newflux=CubicSpline(xx,f)(idx)
    err=np.interp(idx,xx,e)
    q=np.interp(idx,xx,maximum_filter1d((~good).astype(float),size=15))==0.
    q&=(idx>8.)&(idx<len(f)-9.)&np.isfinite(newflux+err)&(newflux>0)
    # Match a continuum on 51 km/s scales. Retain only plausible pixels.
    base=gaussian_filter1d(np.clip(newflux,0.,np.nanmedian(newflux)*12.),51.)
    y=(newflux/np.maximum(base,.001*np.nanmedian(base)))-1.
    u=err/np.maximum(base,.001*np.nanmedian(base))
    q&=(abs(y)<1.)&(u<.12)
    return np.where(q,y,0.),np.where(q,u,1.),q
def hip(grid):
    wh,F,E,_=arrays()
    y=[];valid=[];err=[]
    for f,e in zip(F,E):
        a,b,k=rectified(wh,f,e,np.isfinite(e),VO,grid)
        y.append(a);valid.append(k);err.append(b)
    y=np.array(y);valid=np.array(valid);err=np.array(err)
    dev=abs(y-np.median(y,axis=0))/np.maximum(err,.001)
    wt=1./np.median(err,axis=1)**2
    keep=valid&(dev<6.)
    g=wt[:,None]*keep
    bad=(keep.sum(0)<22)|(np.median(dev,axis=0)>1.45)
    u=(g*y).sum(0)/np.maximum(g.sum(0),1.e-10)
    return u,~bad
def proxies(grid):
    info=simbad();t=[];k=[]
    for label in PROXIES:
        with fits.open(TEMPLDIR/(label+'.fits')) as h:
            d=h[1].data[0];hh=h[0].header
            st=info[info.id.str.replace(' ','')==label].iloc[0]
            v=float(hh.get('ESO QC CCF RV',st.rvz_radvel))
            y,err,ok=rectified(d['WAVE'].astype('d'),d['FLUX'].astype('d'),d['ERR'].astype('d'),d['QUAL']==0,v,grid)
        t.append(y);k.append(ok)
    return np.array(t),np.array(k)
def inputs(refresh=False):
    cached=ST/'twins_aligned.npz'
    if not refresh and cached.exists():return dict(np.load(cached))
    grid=4070.*np.exp(np.arange(0.,np.log(7840./4070.)*C,1.)/C)
    target,usable=hip(grid)
    t,ok=proxies(grid)
    stars=[];sok=[];rows=[]
    tab=pd.read_csv(OUTPUT/'twins_fetched.csv')
    for a in tab.itertuples():
        z=np.load(ROOT/f'g{a.idx:02d}.npz')
        y,e,k=rectified(z['w'],z['f'].astype('d'),z['e'].astype('d'),z['ok'],a.v,grid)
        # Verify velocity registration against one stellar spectrum, by band.
        row=dict(idx=a.idx,star=a.star,vr=a.v)
        for name,x0,x1 in [('blue',4230.,4980.),('green',5000.,5800.),('red',6010.,6760.)]:
            ix=(grid>x0)&(grid<x1)
            r=y[ix];b=target[ix]
            cc=correlate(r,b,mode='same',method='fft')/np.linalg.norm(r)/np.linalg.norm(b)
            j=cc.argmax()
            l,m,s=cc[j-1:j+2]
            row[name+'_cor']=cc[j]
            row[name+'_dv']=j-len(cc)//2+.5*(l-s)/(l-2*m+s)
        row['valid']=bool(row['green_cor']>.88 and abs(row['green_dv'])<2.)
        rows.append(row)
        if not row['valid']:continue
        # Shift only the slow measured zero. Width and residual shift are linear
        # nuisance components in the fit, not new velocity measurements.
        pix=np.arange(len(grid))
        y=CubicSpline(pix,y)(pix+row['green_dv'])
        stars.append(y);sok.append(k)
    q=pd.DataFrame(rows)
    q.to_csv(D/'quality.csv',index=False)
    print(q[['idx','star','green_cor','green_dv','valid']].round(3).to_string(index=False),flush=True)
    assert len(stars)>=14
    obj=dict(grid=grid,target=target,usable=usable,temp=t,tok=ok,stars=np.array(stars),sok=np.array(sok),names=q[q.valid].star.to_numpy(dtype=str))
    np.savez_compressed(cached,**obj)
    return obj
def score_table(center,n,sc,offset,label,ref,templates,groups):
    vv=np.tile(offset,len(templates))
    tt=np.repeat(templates,len(offset))
    primary=abs(vv)>=10.
    results=[];fp=[]
    for condition,sel in groups:
        if sel.sum()<4:continue
        a,err=statsrows(n,sc,np.flatnonzero(sel))
        z=a/np.maximum(err,1.e-9)
        main=pd.DataFrame(dict(name=tt,v=vv,f=a[0],err=err[0],score=z[0],cond=condition))
        fp.append(main)
        for j,name in enumerate(ref):
            s=primary
            im=np.flatnonzero(s)[z[j,s].argmax()]
            row=dict(source=name,cond=condition,star=tt[im],v=vv[im],score=z[j,im],f=a[j,im],
                     maxf=float(np.max(a[j,s])),red_chi=np.nan)
            for temp in templates:
                i=np.argmin(abs(vv-88.5)+(tt!=temp)*1000)
                i2=np.argmin(abs(vv-89.)+(tt!=temp)*1000)
                for k,b in [('f',a),('es',err),('z',z)]:
                    row[temp+'_'+k]=.5*(b[j,i]+b[j,i2])
            results.append(row)
    m=pd.DataFrame(results)
    m.to_csv(D/(label+'_summary.csv'),index=False)
    pd.concat(fp).to_csv(D/(label+'_curves.csv'),index=False)
    print(label,m[m.source=='HIP8152'][['cond','star','v','f','score','maxf',templates[-1]+'_f',templates[-1]+'_z']].round(5).to_string(index=False),flush=True)
def run(label,config='all',npc=5,match=False):
    t=time.monotonic()
    z=inputs()
    w=z['grid'];stars=z['stars'];target=z['target'];ystar=z['sok']
    keep=z['usable']&~inrange(w,LINES+ATM)&(z['tok'].mean(0)>=.66)&(ystar.mean(0)>=.85)
    ix=np.arange(len(stars))
    if config=='top':train=ix[:len(ix)//2]
    elif config=='even':train=ix[::2]
    elif config=='odd':train=ix[1::2]
    else:train=ix
    test=ix[~np.isin(ix,train)]
    mu=stars[train].sum(0)/np.maximum(ystar[train].sum(0),1)
    filled=np.where(ystar,stars,mu)
    basis=filled[train]
    refs=['HIP8152']+list(z['names'][test])
    obs=np.vstack([target[None,:],filled[test]])
    meta=pd.DataFrame(dict(tag=['primary']+['control']*len(test)))
    temp=z['temp']
    tmpnames=PROXIES.copy()
    if match:
        # The primary green comparison repeats the SpecMatch-Emp temperature
        # and velocity, changing only the host basis.
        from hip_spec_static import library_set,load_grid
        from hip_hires_align import esoref
        _,wg,dv,_,_,tms,_=library_set()
        lib,ok=load_grid()
        comb=lib[tms[2]].sum(0)/np.maximum(ok[tms[2]].sum(0),1)
        v,wa,_,_,_=esoref()
        wv=np.interp(wg,wa,v)
        temp=np.vstack([temp,np.interp(w,wv,comb)])
        tmpnames.append('emp4100')
        keep&=(w>5002.)&(w<6390.)
        basis=gaussian_filter1d(basis,2.,axis=1)
        obs=gaussian_filter1d(obs,2.,axis=1)
        temp[:-1]=gaussian_filter1d(temp[:-1],2.,axis=1)
    else:
        temp=temp[[0,1,2,4,5,3]];tmpnames=[PROXIES[i] for i in [0,1,2,4,5,3]]
    center,res,n,sc,offset=band_project(w,1.,keep,basis,temp,meta,obs,npc,step=1950)
    print('project',label,len(train),'test',len(test),keep.sum(),'rms',np.median(res,axis=0).round(6),flush=True)
    green=(center>5000.)&(center<6390.)
    groups=[('all',center>0),('green',green),('blue',center<5000.),('red',center>6390.),
            ('new',~green),('lower',green&(center<5600.)),('upper',green&(center>=5600.))]
    score_table(center,n,sc,offset,label,refs,tmpnames,groups)
    print('elapsed',round(time.monotonic()-t,1),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='data':inputs(True);continue
        label,config,npc,match=arg.split(':')
        run(label,config,int(npc),bool(int(match)))

