"""An independent long-period experiment for the remaining Kepler sample."""
from kepler_design import *
from scipy.spatial import cKDTree
C=TOP/'temper'
NEW='tempered.tsv.gz'
GUARD=[LAB/'roster.csv.gz',TOP/'ttv/sample.csv',*[TOP/'ttv'/k/'roster.csv'for k in ('bonus','side','singles','frontier')]]
def fetch_new():
    v=dict(targets()['output.tsv.gz'])
    v.update({'-out.max':'250000','Teff':'<6300','Rad':'<1.3'})
    return fetch(META/NEW,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode(v),allow=80000000)
def xyz(x):
    a=np.radians(x.ra.to_numpy());d=np.radians(x.dec.to_numpy())
    return np.c_[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]
def protective(st):
    ids=set(EXCLUDE);sources=[]
    for f in GUARD:
        t=pd.read_csv(f)
        ids.update(t.KIC.dropna().astype(int))
        if 'donor'in t:
            ids.update(pd.to_numeric(t.donor,errors='coerce').dropna().astype(int))
        sources.append(t[['ra','dec']].dropna())
    z=pd.concat(sources+[st.loc[st.KIC.isin(ids),['ra','dec']]],ignore_index=True).drop_duplicates()
    return ids,cKDTree(xyz(z))
def roster():
    st=ingest('ks.csv.gz').rename(columns={'kepid':'KIC'})
    k=ingest('koi.csv.gz')
    cols=ingest('input.tsv.gz')
    host=ingest(NEW)
    prior,tree=protective(st)
    x=host.merge(cols,on='KIC',validate='1:1').merge(st,on='KIC',validate='1:1')
    n=x.st_quarters.str.count('1')
    good=(n>=12)&(x.dutycycle>=.65)&(x.dataspan>=1140)&(x.kepmag<17.3)&(x.GOF>.012)&(x.RUWE<1.35)&(x.Ncomp.fillna(0)==0)&(x.plx>6.*x.e_plx)&(x.rrmscdpp03p0>4)&(x.rrmscdpp06p0>4)&x.Rad.between(.09,1.17)&x.Mass.between(.07,1.29)&(x.Teff<6060)&(x.E_Rad/x.Rad<.19)&~x.KIC.isin(prior)
    x=x[good].copy()
    x['old_sep']=np.degrees(2*np.arcsin(tree.query(xyz(x))[0]/2.))*3600
    x['nq']=x.st_quarters.str.count('1')
    live=k[k.koi_disposition.isin(['CONFIRMED','CANDIDATE'])]
    x['nknown']=x.KIC.map(live.groupby('kepid').size()).fillna(0).astype(int)
    x['nfp']=x.KIC.map(k[k.koi_disposition=='FALSE POSITIVE'].groupby('kepid').size()).fillna(0).astype(int)
    x['lum']=10.**x.Lum
    for f,name in zip(hz_bound(x.Teff),['rv','rg','mg','em']):
        x['p'+name]=365.256*(x.lum/f)**.75/np.sqrt(x.Mass)
    x['hzmin']=np.maximum(3.05,x.prv*.91)
    x['hzmax']=np.minimum(440.,x.pem*1.04)
    x['pivot']=np.minimum(x.prg,np.sqrt(x.prv*x.hzmax))
    x['td']=1.8149*x.Rad/x.Mass.pow(1/3)*x.prg.pow(1/3)
    x['d1']=1.e6/(109.076*x.Rad)**2
    x['noise']=x.rrmscdpp06p0*(6/(x.td*(x['pivot']/x.prg)**(1/3))).clip(.48,3.)**.27
    x['per']=x.d1/x.noise
    x['z1']=x.per*np.sqrt(x.dutycycle*x.dataspan*.72/x['pivot'])*.92
    x['nnom']=x.dutycycle*x.dataspan/x['pivot']
    x['priority']=np.log(np.minimum(x.z1,20.))+.30*np.log(np.minimum(x.nnom,18.))+1.20*(x.nknown>0)+.36*(x.nknown>1)+.17*(x.kepmag<13.5)+.30*(x.Teff<4900)-.5*(x.nfp>0)
    q=live.merge(x[['KIC','prv','pem','Rad']],left_on='kepid',right_on='KIC')
    q['rp0']=109.076*q.Rad*np.sqrt(q.koi_depth/1.e6)
    q=q[q.koi_period.between(.96*q.prv,1.05*q.pem)&(q.rp0<3.7)&(q.koi_period<435.)]
    x=x[x.old_sep.gt(120)&(x.prv<373)&(x.nnom>3.)&(x.z1>1.39)&(x.per>0.68)&np.isfinite(x.priority)].copy()
    x['control']=x.KIC.isin(q.kepid)
    return x.sort_values(['control','priority','KIC'],ascending=[False,False,True]),q,k
def inventory():
    x,q,k=roster()
    print(len(x),len(x[x.control]),len(x[x.old_sep>=300]))
    print(x.groupby(pd.cut(x.prv,[0,60,100,150,200,250,300,350,450]),observed=True).agg(n=('KIC','size'),nknown=('nknown',lambda t:sum(t>0)),z1=('z1','median'),earth=('z1',lambda t:sum(t>3.3)),z2=('z1',lambda t:sum(t>2.1))).round(1))
    print(q[q.kepid.isin(x.KIC)].sort_values('koi_model_snr',ascending=False)[['kepid','kepler_name','koi_period','koi_model_snr','koi_disposition','rp0']].round(3).head(24).to_string(index=False))
if __name__=='__main__':
    if sys.argv[1]=='get':fetch_new()
    elif sys.argv[1]=='list':inventory()

def allocate():
    x,q,k=roster()
    tree=cKDTree(xyz(x))
    banned=set()
    selected=[]
    for j,a in enumerate(tree.query_ball_point(xyz(x),r=2*np.sin(np.deg2rad(120./3600.)/2))):
        if j in banned:continue
        selected.append(j)
        banned.update(a)
    x=x.iloc[selected].copy()
    x['train'],x['test']=zip(*(assign(r.KIC,r.st_quarters)for r in x.itertuples(index=False)))
    assert x.KIC.is_unique and (x.hzmin<x.hzmax).all()
    d=k[k.kepid.isin(x.KIC)].copy()
    d['benchmark']=d.kepoi_name.isin(q.kepoi_name)
    assert set(d[d.benchmark].kepid)==set(x[x.control].KIC)
    return x,d
def seal():
    dest=C/'allocation.json'
    if dest.exists():raise RuntimeError('A split already exists')
    x,d=allocate()
    for t,n in [(x,'roster'),(d,'published')]:
        t.to_csv(C/(n+'.csv.gz'),index=False,compression=dict(method='gzip',mtime=0))
    z=dict(utc=stamp(),quarter_dates=DATES,files={n:hashf(C/n) for n in ['design.md','published.csv.gz','roster.csv.gz']},
        masks={str(n.relative_to(TOP)):hashf(n) for n in GUARD},software={n:hashf(TOP/'src'/n) for n in
       ['temper_design.py','temper_discovery.py','kepler_design.py','kepler_catalogs.py','kepler_search.py','kepler_get.py','mixed_review.py','get_lc.py','select_stars.py','find.py','sequences.cpp']},
       sources={k:json.loads((META/(k+'.meta')).read_bytes()) for k in ['ks.csv.gz','input.tsv.gz','koi.csv.gz',NEW]},
       sky_exclusion_arcsec=120,control_hosts=x[x.control].KIC.tolist(),count=len(x),science=int((~x.control).sum()),known=int(((x.nknown>0)&~x.control).sum()),
       train=sum(len(a.split())for a in x.train),reserved=sum(len(a.split())for a in x.test))
    dest.write_text(json.dumps(z,indent=2)+'\n')
    dest.with_suffix('.sha256').write_text(hashf(dest)+'  allocation.json\n')
    print(hashf(dest),len(x),sum(x.control),z['known'],z['train'],z['reserved'],flush=True)
def verify_plan():
    p=C/'allocation.json'
    assert hashf(p)==p.with_suffix('.sha256').read_text().split()[0]
    v=json.loads(p.read_bytes())
    for k,h in v['files'].items():assert hashf(C/k)==h
    for k,h in v['software'].items():assert hashf(TOP/'src'/k)==h
    x=pd.read_csv(C/'roster.csv.gz',dtype={'st_quarters':str,'train':str,'test':str})
    assert x.KIC.is_unique and v['count']==len(x)
    assert set(x[x.control].KIC)==set(v['control_hosts'])
    assert x.old_sep.min()>120
    assert cKDTree(xyz(x)).query_pairs(2*np.sin(np.deg2rad(120./3600.)/2))==set()
    for r in x.itertuples():
        i=list(map(int,r.train.split()));h=list(map(int,r.test.split()))
        assert set(i).isdisjoint(h) and len(h)>=3
        assert sorted(i+h)==[j for j,v0 in enumerate(r.st_quarters,1)if v0=='1']
    return x,v
if __name__=='__main__'and sys.argv[1]=='seal':seal();verify_plan()
