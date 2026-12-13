"""Detector-space localization of P40 and known control transits in both cadences.
The primary combination uses each passage once. Each two-minute observation is
kept separate from overlapping twenty-second data. Sky offsets in arcseconds.
"""
from hip_fastpixels import *
from hip_chain import load
from functools import lru_cache
PXDIR=OUT/'pixels'
PXDIR.mkdir(exist_ok=True)
@lru_cache(None)
def shape(label):
    if label=='long':
        a=load('hybrid_gp')
        return tuple(a[['t0','p','k','impact','dur','u','v']].median())
    v=pd.read_csv(OUT/'first_native_fits.csv')
    v=v[(v.label==label)&(v.field=='PDCSAP_FLUX')].iloc[0]
    return v.epoch,v.period,v.k,v.b,v.durh/24.,.319,.265
def segh(sec,px,label,cy,span=None,mask='clean'):
    e,p,k,b,d,u,v=shape(label)
    tc=e+p*cy;cube,a,m,wh=px
    t=a['TIME'];q=a['QUALITY'];cad=a['CADENCENO']
    span=span or (.62 if label=='long' else .5)
    ok=(q==0) if mask=='clean' else ((q&~(4096|512))==0)
    ix=np.flatnonzero(ok&np.isfinite(t)&(abs(t-tc)<span)&~others(t,ex=label)&np.isfinite(cube).all((1,2)))
    if len(ix)<60:return
    groups=np.cumsum(np.r_[0,np.diff(t[ix])>.25])
    ix=ix[np.isin(groups,np.unique(groups[abs(t[ix]-tc)<d*.52]))]
    if len(ix)<60 or np.sum(abs(t[ix]-tc)<d*.5)<26 or np.sum(abs(t[ix]-tc)>.58*d)<32:return
    z=cube[ix].astype(float)[:,m].sum(1)
    tm=t[ix];x=tm-tc
    y=(z/np.median(z[abs(x)>.57*d])-1.)*1e6
    X=np.c_[np.ones(len(x)),x]
    est=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
    keep=abs(est)<max(7.*mad(est),6200.)
    return Segment(sec,cy,tc,tm[keep],y[keep],np.ones(np.sum(keep)),X[keep],q[ix][keep],cad[ix][keep],z[keep],'pixels',label)
def multi(tab):
    valid=tab[np.isfinite(tab[['se_e','se_n','cov_en','de','dn']]).all(axis=1)]
    mean,s,sep,z=combine(valid)
    return dict(n=len(valid),se_e=s[0],se_n=s[1],de=mean[0],dn=mean[1],sep=sep,nsigma=z)
def run():
    rows=[]
    for sec,cad in [(30,120),(97,20),(107,120),(108,120),(107,20),(108,20),(97,120)]:
        px=pix(sec) if cad==20 else pixel_data(sec)
        for label in ['long','b','c']:
            e,p,k,b,d,u,v=shape(label)
            for cy,_ in tcenters(sec,label):
                for mask in (['clean','extended'] if sec==97 and label=='long' else ['clean']):
                    s=segh(sec,px,label,cy,mask=mask)
                    if s is None:continue
                    g=-transit(s.t-s.ref,p,k,b,d,u,v,exp=cad/86400.,n=3 if cad==120 else 1)/(k*k*1e6)
                    for point in (['motion','linear','quadratic'] if label=='long' else ['motion']):
                        name=f'p{sec}_{cad}_{mask}_{point}_{label}_{cy}'
                        z=image(sec,s,px,point=point,dp=0.,dt=0.,shape=g,storefile=PXDIR/(name+'.npz'))
                        if 'de' not in z:continue
                        rows.append(dict(file=name,cadence=cad,selection=mask,**z))
        del px
    x=pd.DataFrame(rows);x.to_csv(OUT/'localize.csv',index=False)
    long=x[(x.label=='long')&(x.selection=='clean')]
    use=long[long.point=='motion']
    print(use[['sec','cadence','samples','pipeline','pipeline_err','flux_z','de','se_e','dn','se_n','chi','offset_sigma']].round(3).to_string(index=False))
    rows=[]
    for (lab,method),a in x[x.selection=='clean'].groupby(['label','point']):
        for sel,b in [('primary',a[(a.cadence==np.where(a.sec==97,20,120))]),
                      ('prefer20',a[(a.cadence==np.where(a.sec==30,120,20))]),('only120',a[a.cadence==120]),
                      ('only20',a[a.cadence==20])]:
            if len(b):rows.append(dict(label=lab,basis=method,select=sel,**multi(b)))
    d=pd.DataFrame(rows)
    d.to_csv(OUT/'localize_combinations.csv',index=False)
    print(d[(d.basis=='motion')|(d['select']=='primary')].round(3).to_string(index=False))
if __name__=='__main__':run()

