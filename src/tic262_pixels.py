"""Localize the seven individual dips, compare nearby stars and both signals."""
from tic262_fit import *
from multi_same import data,ps,prep,stat,fitpos,common,visit
from multi_controls import get_cal
from multi_peers import one
from functools import lru_cache
@lru_cache(None)
def models():
    return [SimpleNamespace(label=name,**samples(name).median(numeric_only=True).to_dict())for name in ['short','main']]
def events(s):
    for k,m in enumerate(models()):
        for j in cycles(lc(T,s),m.period,m.epoch,m.days):
            if (k==1 and s in OBS)or(k==0 and s in [23,24]):
                yield k,j,float(m.epoch+j*m.period)
def get():
    from gaia import neighbors
    x=ps.gettic(T)
    w=neighbors(T);v=neighbors(T,rel=3)
    cat=ps.catalog(T)
    cat.to_csv(HOME/'sky.csv',index=False)
    print('field',cat[['primary','source_id','r','mag','parallax','ruwe','radial_velocity']].head(6).round(4).to_string(index=False),flush=True)
    for s in SECS:
        tm=[u for _,_,u in events(s)]
        print(s,tm,flush=True)
        ps.retrieve(T,s,tm,k='tp',span=1.08)
        get_cal(T,s)
        ps.prfgeom(T,s,'tp')
def peers():
    for s in SECS:one(T,s,[u for _,_,u in events(s)])
@lru_cache(None)
def ref(s):
    a=data(T,s,'tp',True)
    ok=a.ok&np.isfinite(a.pos).all(axis=1);bg=ok.copy()
    for m in models():bg&=abs(delta(a.t,m.period,m.epoch))>.90*m.days
    med=np.nanmedian(a.f[bg],axis=0).astype(float)
    # Gaia resolves both G-band images but the RP and TIC photometry blend
    # the binary. Do not assign the full blended count rate to each star.
    # The projected separation is only .017 TESS pixel. Model the pair at
    # the estimated flux centroid, with the full measured TIC normalization.
    cat=ps.coords(T,s,'tp').copy()
    ii=cat.index[(cat.r>.01)&(cat.r<.80)]
    assert len(ii)==1
    frac=1./(1.+10.**(.4*1.17))
    for coord in ['x0','y0']:cat.loc[0,coord]+=frac*(cat.loc[ii[0],coord]-cat.loc[0,coord])
    cat=cat.drop(index=ii).reset_index(drop=True)
    r=ps.fitref(T,s,'tp',med.reshape(a.shape),catalog_override=cat)
    r.empirical=(r.med-(r.model-r.star*r.f))/r.f
    return a,r,ok
def positions():
    from scipy.stats import chi2
    rows=[];tests=[];known=models()
    for mode in ['motion','quadsky','sky','plain']:
        d=[[],[]]
        for s in SECS:
            obs=ref(s)
            for k,j,mid in events(s):
                v=visit(T,s,k,j,known,mode,True,obs)
                if v is not None:d[k].append(v)
        for cal,cov in [('emp','white'),('emp','mix'),('emp','frame'),('lib','white')]:
            info=dict(mode=mode,cal=cal,cov=cov);fits=[]
            for k,g in enumerate(d):
                for u in g:
                    prep(u,cov)
                    z=fitpos([u],cal)
                    rows.append(dict(**info,s=u.s,name=known[k].label,cy=u.meta['cy'],**z))
                z=fitpos(g,cal)
                rows.append(dict(**info,s=-1,name=known[k].label,cy=-99,**z))
                fits.append(z)
            z=common(d,cal)
            diff=max(0.,2.*(sum(w['ll']+w['gain'] for w in fits)-z['peakll']))
            tests.append(dict(**info,sep_e=fits[0]['east']-fits[1]['east'],sep_n=fits[0]['north']-fits[1]['north'],dchi=diff,prob=chi2.sf(diff,2),**z))
    b=pd.DataFrame(rows);q=pd.DataFrame(tests)
    b.to_csv(HOME/'positions.csv',index=False);q.to_csv(HOME/'joint.csv',index=False)
    print(b[(b['mode']=='motion')&(b.cal=='emp')&(b['cov']=='white')][['s','name','cy','east','north','se','sn','gain','dep','err','z']].round(2).to_string(index=False))
    print(q[(q.cal=='emp')&(q['cov']=='white')].round(3).to_string(index=False))
if __name__=='__main__':
    for arg in sys.argv[1:]:dict(get=get,peers=peers,positions=positions)[arg]()
