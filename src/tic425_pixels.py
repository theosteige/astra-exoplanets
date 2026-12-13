"""Source tests for the additional period and comparison with prior signals."""
from tic425_lock import *
import focus_scene as ps
from multi_same import data,prep,stat,fitpos,visit,common,at
from functools import lru_cache
from scipy.stats import chi2
OTHERS[T]=[13]
def models():return [body(j)for j in range(3)]
def events(s):
    v=lc(T,s)
    for j,m in enumerate(models()):
        if s==13 and j:continue
        for i in cycles(v,m.period,m.epoch,m.days):
            mid=m.epoch+m.period*i
            if np.sum((abs(v.t-mid)<.5*m.days)&v.ok)>2:yield j,int(i),float(mid)
@lru_cache(None)
def frame(s,ctl=True):
    k='tp' if s!=13 else 'ffi'
    a=data(T,s,k,ctl if k=='tp'else False)
    ok=a.ok&np.isfinite(a.pos).all(axis=1);bg=ok.copy()
    for m in models():bg&=abs(delta(a.t,m.period,m.epoch))>.86*m.days
    img=np.nanmedian(a.f[bg].astype(float),axis=0)
    r=ps.fitref(T,s,k,img.reshape(a.shape))
    r.empirical=(r.med-(r.model-r.star*r.f))/r.f
    return a,r,ok
def make(mode='motion',ctl=True,skip_prior=False):
    d={0:[],1:[],2:[]}
    ms=models()
    for s in SECS+([13]if not skip_prior else []):
        f=frame(s,ctl)
        for k,i,mid in events(s):
            if skip_prior and k:continue
            u=visit(T,s,k,i,ms,mode,True,f)
            if u is not None:
                u.k='tp' if s!=13 else 'ffi'
                d[k].append(u)
    return d
def stars():
    df=ps.catalog(T).copy()
    df['E']=3600.*(df.ra-df.ra[0])*np.cos(np.deg2rad(df.dec[0]))
    df['N']=3600.*(df.dec-df.dec[0])
    return df
def sep(u,r):
    years=2000.+(u.tc+2457000.-2451545.)/365.25-r.ref_epoch
    z=u.r.cat.iloc[0]
    a=r.E+years*((r.pmra if np.isfinite(r.pmra)else 0.)-z.pmra)/1000.
    b=r.N+years*((r.pmdec if np.isfinite(r.pmdec)else 0.)-z.pmdec)/1000.
    return a,b
def checks(ctl=True):
    stars0=stars();c=stars0[(stars0.mag<18.55)&(stars0.r<65.)]
    rows=[];cont=[];test=[]
    for mode in (['motion','motioncut','quadsky','sky','plain'] if ctl else ['motion','quadsky']):
        d=make(mode,ctl)
        for cov,cal in [('white','emp'),('mix','emp'),('frame','emp'),('white','lib'),('mix','lib')]:
            meta=dict(mode=mode,cov=cov,cal=cal,ctl=ctl)
            for k,group in d.items():
                for u in group:
                    prep(u,cov)
                    if cov=='white'and cal=='emp':
                        rows.append(dict(**meta,s=u.s,k=k,cy=u.meta['cy'],sample='visit',**fitpos([u],cal)))
                if group:rows.append(dict(**meta,s=0,k=k,cy=-99,sample='total',**fitpos(group,cal)))
            vs=d[0]
            groups={'all':vs,'spoc':[u for u in vs if u.s!=13],'old':[u for u in vs if u.s==13],'clean':[u for u in vs if u.meta['overlap']==0]}
            if mode=='motion' and cal=='emp':
                groups.update({'drop'+str(s):[u for u in vs if u.s!=s]for s in SECS})
            for tag,g in groups.items():
                if not g:continue
                z=stat(g,cal=cal);a=fitpos(g,cal)
                if tag!='all':rows.append(dict(**meta,s=0,k=0,cy=-99,sample=tag,**a))
                for r in c.itertuples():
                    pos=[sep(u,r)for u in g];x,y=zip(*pos)
                    m=stat(g,x,y,cal=cal,diff=True)
                    cont.append(dict(**meta,tag=tag,id=r.id,tic=r.ID,mag=r.mag,e=r.E,n=r.N,arcsec=r.r,nobs=len(g),loss=z['ll']-m['ll'],z0=z['z'],**m))
                if tag not in ['all','spoc'] or not all(len(d[k])for k in [1,2]):continue
                ref=[d[1],d[2]]
                for loc,ctl0 in [('first',ref[:1]),('second',ref[1:]),('both',ref)]:
                    h=common(ctl0,cal);t=common(ctl0+[g],cal)
                    dd=max(0.,2.*(h['peakll']+a['ll']+a['gain']-t['peakll']))
                    test.append(dict(**meta,tag=tag,ref=loc,de=a['east']-h['east'],dn=a['north']-h['north'],dchi=dd,pref=chi2.sf(dd,2),**t))
    for what,items in [('locations',rows),('neighbors',cont),('controls',test)]:
        pd.DataFrame(items).to_csv(HOME/f'{what}_{int(ctl)}.csv',index=False)
    q=pd.DataFrame(rows)
    print(q[(q['mode']=='motion')&(q['cov']=='white')&(q.cal=='emp')&((q.k==0)|(q['sample']=='total'))][['s','k','sample','cy','east','north','se','sn','gain','dep','err','z']].round(3).to_string(index=False),flush=True)
    m=pd.DataFrame(cont)
    print(m[(m['mode']=='motion')&(m.cal=='emp')&(m.tag=='all')&(m.arcsec>0)].sort_values('loss').groupby('cov').head(3)[['cov','id','arcsec','e','n','loss','z']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    forecast()
    for k in sys.argv[1:]:checks(k=='six')
