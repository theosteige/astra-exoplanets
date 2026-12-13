"""Relative chromospheric indices from the ESO and KOA spectra of HIP 8152.
Requires hip_hires_align.py and precomputed order solutions. These values are
for differential activity only. They do not define a Mount Wilson S calibration.
"""
from hip_hires_align import *
from scipy.interpolate import BSpline
from functools import lru_cache
from hip_rv import data,FR
from scipy.stats import f as fisher
from scipy.ndimage import gaussian_filter1d
LINES={91:[('V',3901.07,20.,0),('K',3933.664,1.09,1)],
       90:[('K2',3933.664,1.09,1),('H',3968.470,1.09,1)],
       89:[('R',4001.07,20.,0)],
       54:[('h1',6550.870,10.75,0),('Ha06',6562.808,.60,0),('Ha16',6562.808,1.60,0),('h2',6580.310,8.75,0)]}
@lru_cache(None)
def calref(ground=True):
    fn=HD/'hip_spec.npz'
    if not fn.exists():
        w,y,e,v=arrays()
        # Preserve broad absorption relative to the median spectrum.
        z=y/np.median(y[:,(w>4210.)&(w<4360.)],axis=1)[:,None]
        med=np.median(z,axis=0)
        good=np.isfinite(med)&(med>0)
        u=np.interp(w,w[good],med[good])
        np.savez_compressed(fn,w=w,u=u)
    v=np.load(fn)
    y=gaussian_filter1d(v['u'],4.4) if ground else v['u']
    return CubicSpline(v['w'],y,extrapolate=False)
def filterband(w,center,width,tri):
    c=air2ref(center)
    wd=width*c/center
    edge=(w[:-1]+w[1:])*.5
    e=np.r_[2*w[0]-edge[0],edge,2*w[-1]-edge[-1]]
    u=(e-c)/wd
    if tri:
        F=np.where(u<0.,.5*np.clip(1.+u,0.,1.)**2,1.-.5*np.clip(1.-u,0.,1.)**2)
    else:F=np.clip(u+.5,0.,1.)
    return np.diff(F)
def align(w,f,err,template,sel,add=False):
    # Local multiplicative transfer function in wavelength, optional additive pedestal.
    # Mask active line cores in transfer fit.
    use=sel&(template>0)&np.isfinite(template+f+err)&(err>0)&(f>0)
    if use.sum()<500:return
    c=np.median(f[use]/template[use])
    e0=err.copy()
    knots=np.linspace(w[0],w[-1],int(np.ptp(w)/10.)+2)
    B=BSpline.design_matrix(w,np.r_[[knots[0]]*3,knots,[knots[-1]]*3],3).toarray()
    X=B*template[:,None]
    if add:X=np.c_[X,np.ones_like(w),(w-w.mean())/np.ptp(w)]
    # Prevent the deepest stellar lines from dominating relative calibration.
    qerr=np.maximum(err,c*.018*template)
    for j in range(5):
        x=X[use];sig=qerr[use]
        sol=np.linalg.lstsq(x/sig[:,None],f[use]/sig,rcond=1.e-8)[0]
        hat=X@sol
        diff=(f-hat)/qerr
        scat=max(fwidth(diff[use]),1.)
        use&=abs(diff)<4.5*scat
        if use.sum()<500:return
    scale=B@sol[:B.shape[1]]
    off=X[:,-2:]@sol[-2:] if add else 0.
    if np.median(scale)<=0:return
    valid=np.isfinite(f+err+template)&(template>0)&(scale>.09*c)&(err>0)
    s=np.where(valid,scale,1.)
    y=(f-off)/s
    sig=err/s
    # Reject only gross positive excursions above the expected line profile.
    mask=valid&((y-template)<np.maximum(10.*sig,.22*np.median(template[use])))
    return y,sig,mask,scat
def measure(w,f,e,n,ground=True,add=False,inject=0.):
    temp=calref(ground)(w)
    m=np.ones(len(w),bool)
    core=np.zeros(len(w),bool)
    for cid in (3933.664,3968.470,6562.808):
        m&=abs(w-air2ref(cid))>1.65
        core|=abs(w-air2ref(cid))<1.2
    m[:12]=False;m[-12:]=False
    if inject:
        f=f.copy()
        f[core]*=(1.+inject)
    res=align(w,f,e,temp,m,add=add)
    if res is None:return {}
    y,sig,ok,sc=res
    out={f'noise{n}':sc}
    for label,cen,wid,tri in LINES[n]:
        tr=filterband(w,cen,wid,tri)
        good=ok&(tr>0.)
        if tr[good].sum()<.975:continue
        s=tr[good]/tr[good].sum()
        base=s@temp[good]
        a=s@y[good];er=np.linalg.norm(s*sig[good])
        if a<=0 or base<=0:continue
        out[label]=a;out['e'+label]=er
        out['rel'+label]=a/base
    return out
def combine(a):
    for col in ['V','R','K','K2','H','h1','h2','Ha06','Ha16']:
        for pre in ['','e','rel']:
            k=pre+col
            if k not in a:a[k]=np.nan
    for label,cores,ref in [('HK',['H','K'],['V','R']),('HK2',['H','K2'],['V','R']),
                            ('K_V',['K'],['V']),('H_R',['H'],['R']),
                            ('A06',['Ha06'],['h1','h2']),('A16',['Ha16'],['h1','h2'])]:
        num=sum(a[v] for v in cores)
        den=sum(a[v] for v in ref)
        vnum=sum(a['e'+v]**2 for v in cores)
        vden=sum(a['e'+v]**2 for v in ref)
        a[label]=num/den
        a['e'+label]=a[label]*np.sqrt(vnum/num**2+vden/den**2)
    return a
def hires(partial=False,use_missing=False,inject=0.):
    rows=[]
    a=meta();rv=data().query('I==0').reset_index(drop=True)
    for c,wanted in [(1,[91,90,89]),(3,[54])]:
        f=HD/f'aligned_{c}{"_partial" if partial else ""}.csv'
        if not f.exists():continue
        tab=pd.read_csv(f)
        tab=tab[tab.order.isin(wanted)&(tab['corr']>.84)&(tab.rms<.32)]
        for i,ds in tab.groupby('obs'):
            r=a.iloc[i]
            if not locator(r,c,'Err').exists() and not use_missing:continue
            info={j.qidx:j._asdict() for j in ds.rename(columns={'j':'qidx'}).itertuples()}
            row=rv.iloc[i]
            item=dict(obs=i,t=row.t,inst='HIRES',koaid=r.koaid,airmass=r.airmass,exptime=r.exptime,deck=r.deckname,ccd=c)
            for j,x,q,y,e,h in orders(r,c):
                if j not in info:continue
                n=info[j]['order']
                w=waveform(info[j],x,c,n)
                if not np.isfinite(e).any() and use_missing:
                    e=np.hypot(10.,np.sqrt(abs(y)))
                item.update(measure(w,y,e,n,inject=inject))
                item.update({'alt_'+k:v for k,v in measure(w,y,e,n,add=True).items()})
            rows.append(item)
    z=pd.DataFrame(rows)
    keys=['obs','t','inst','koaid','airmass','exptime','deck']
    return z.drop(columns='ccd').groupby(keys,as_index=False).first()
def eso(inject=0.):
    w,F,E,dv=arrays()
    dates=metadata()
    rows=[]
    for i,r in dates.iterrows():
        item=dict(obs=i,t=r.dace_t,inst='ESPRESSO',koaid=f'ESO_{int(r.idx)}',deck=r.unit)
        for n in LINES:
            wave=wavebase(1 if n>=75 else 3)[n]
            m=(w>wave[0])&(w<wave[-1])
            item.update(measure(w[m],F[i,m],E[i,m],n,False,inject=inject))
            item.update({'alt_'+k:v for k,v in measure(w[m],F[i,m],E[i,m],n,False,True).items()})
        rows.append(item)
    return pd.DataFrame(rows)
def qc(a):
    z=a.filter(regex='^alt_').rename(columns=lambda x:x[4:])
    v=combine(a.drop(columns=a.filter(regex='^alt_').columns).copy())
    w=combine(z.copy()).add_prefix('alt_')
    q=pd.concat([v,w],axis=1)
    r=data().drop(columns=['year','season'])
    df=r.merge(q,on=['inst','t'],how='left')
    assert len(df)==len(r)
    return df
def report(df):
    for name,a in df.groupby('inst'):
        rows=[]
        for key in ['HK','HK2','K_V','H_R','A06','A16','alt_HK','alt_A06','alt_A16']:
            ek=key.replace('alt_','alt_e') if key.startswith('alt_') else 'e'+key
            z=a.dropna(subset=[key])
            if len(z)<5:continue
            scale=fwidth(z[key].values)
            use=z[abs(z[key]-z[key].median())<4.5*scale]
            rows.append(dict(key=key,n=len(z),good=len(use),med=z[key].median(),scat=scale,eps=z[ek].median(),ratio=scale/z[ek].median(),
                             orig=use[key].corr(use.shk),alt=use[key].corr(use.shk20),ha=use[key].corr(use.ha),noise=use[key].corr(use.err)))
        print(name,flush=True)
        if rows:print(pd.DataFrame(rows).round(5).to_string(index=False),flush=True)
def run(partial=False,inject=0.):
    vk=hires(partial,partial,inject);ve=eso(inject)
    z=qc(pd.concat([vk,ve],ignore_index=True))
    z.to_csv(HD/('activity'+('_partial' if partial else '')+('_inj' if inject else '')+'.csv'),index=False)
    report(z)
    return z
if __name__=='__main__':run()
