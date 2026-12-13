"""Portable figure data. Measurement points use out-of-event baselines only.
Depth values are separate from the display and include correlated noise.
"""
from tic425_phot import *
from astropy.time import Time
from pathlib import Path
FIG=Path('figures/toi2215');FIG.mkdir(exist_ok=True,parents=True)
def binned(a,minutes):
    t=a.h.to_numpy()
    use=(abs(t)<5.5)
    g=a[use]
    y=g.flux.to_numpy()
    err=g.err.to_numpy()
    z=np.floor(g.h.to_numpy()*60/minutes).astype(int)
    z-=z.min()
    wt=err**-2
    n=np.bincount(z)
    a=np.bincount(z,weights=wt)
    ok=a>0
    def avg(x):return np.bincount(z,weights=np.asarray(x)*wt)[ok]/a[ok]
    return np.column_stack([avg(g.h),avg(y),a[ok]**-.5,avg(g.other),n[ok],avg(g.prediction)]).round(4)
def prepare():
    m=body(0);xx=np.linspace(-5.5,5.5,221)
    tab=pd.read_csv(HOME/'event_profiles.csv')
    tab=tab[(tab.how=='sub')&(tab.deg==1)&(tab.width==3.)]
    profiles=[];series={};st=[]
    for source in ['pdc','sap']:
        data=[];parts=[]
        for w in allvis(source,'sub'):
            x=w.x*24.
            oot=(abs(w.x)>.74*m.days)&(w.known<.1)
            if oot.sum()<10:oot=(abs(w.x)>.74*m.days)
            b=np.linalg.lstsq(w.X[oot]/w.err[oot,None],w.y[oot]/w.err[oot],rcond=None)[0]
            y=w.y-w.X@b
            df=pd.DataFrame(dict(source=source,sector=w.s,cycle=w.cy,btjd=w.t,mid=w.tc,h=x,flux=y,other=-w.known,prediction=-w.g*m.depth,err=w.err,oot=oot))
            parts.append(df);profiles.append(df)
            known=np.sum([p.depth*template(p,delta(w.tc+xx/24.,p.period,p.epoch),w.dt)for p in models()[1:]],axis=0)
            a=tab[(tab.cy==w.cy)&(tab.source==source)].iloc[0]
            c=dict(s=w.s,cy=w.cy,mid=w.tc,date=Time(2457000.+w.tc,format='jd',scale='tdb').isot[:10],dep=round(a.depth),se=round(.5*(a.lo+a.hi)),n=int(a.nin),mix=bool(w.overlap>1.),test=w.s==13)
            c['curve']=np.c_[xx,-m.depth*template(m,xx/24.,w.dt),-known].round(3).tolist()
            for b in [30,45,60]:
                z=binned(df,b)
                c[str(b)]=z.tolist()
                st.append(pd.DataFrame(z,columns='hours flux sigma known n model'.split()).assign(mode=source,cy=w.cy,minutes=b))
            data.append(c)
        allp=pd.concat(parts)
        g={}
        for k,q in [('discovery',allp[allp.sector!=13]),('forecast',allp[allp.sector==13]),('distinct',allp[~allp.cycle.isin([-27,128])]),('all',allp)]:
            g[k]={str(b):binned(q,b).tolist()for b in [30,45,60]}
        series[source]=dict(rows=data,fold=g)
    out=json.dumps(dict(period=m.period,epoch=m.epoch,duration=m.hours,depth=m.depth,**series),allow_nan=False,separators=(',',':'))
    (FIG/'visit_data.json').write_text(out)
    pd.concat(profiles,ignore_index=True).to_csv(FIG/'exposures.csv',index=False,float_format='%.9f')
    pd.concat(st,ignore_index=True).to_csv(FIG/'bins.csv',index=False)
    print('exposures',len(pd.concat(profiles)),len(out))
def deblend():
    from tic425_aperture import make
    j=json.loads((FIG/'visit_data.json').read_text())
    rows=[];g={}
    for key in ['psf4','core','wide']:
        g[key]=[]
        for which in [0,1]:
            obs=[]
            for s in [13]+SECS:
                for k,cy,tc in events(s):
                    if k:continue
                    w=make(s,cy,tc,False,key,which,'motion')
                    outside=abs(w.x)>.74*body(0).days
                    co=np.linalg.lstsq(w.X[outside]/w.err[outside,None],w.y[outside]/w.err[outside],rcond=None)[0]
                    y=w.y-w.X@co
                    t=pd.DataFrame(dict(rule=key,which=which,sector=s,cy=cy,h=w.x*24.,err=w.err,flux=y,other=0.,prediction=-w.g*body(0).depth*(1. if which==0 else w.leak)))
                    obs.append(t);rows.append(t)
            a=pd.concat(obs)
            g[key].append({str(b):binned(a,b).tolist() for b in [30,45,60]})
    j['field']=g
    (FIG/'visit_data.json').write_text(json.dumps(j,allow_nan=False,separators=(',',':')))
    pd.concat(rows).to_csv(FIG/'two_sources.csv',index=False,float_format='%.9f')
def build():
    page=Path('src/tic425_view.html').read_text()
    (FIG/'visits.html').write_text(page.replace('@@DATA@@',(FIG/'visit_data.json').read_text()))
if __name__=='__main__':
    for arg in sys.argv[1:]:globals()[arg]()
