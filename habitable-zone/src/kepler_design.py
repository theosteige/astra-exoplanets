"""A quarter-level blind discovery allocation for the original Kepler mission.

Q1-Q17 time series only. The NASA DR25 observed-quarter bitmap is read in
chronological order. Actual data availability can differ. No inference about
transit existence is made from the bitmap, catalogue noise or KOI fields.
"""
from kepler_catalogs import *
from select_stars import hz_bound
import pandas as pd
import numpy as np
DATES=['2009131105131','2009166043257','2009259160929','2009350155506','2010078095331','2010174085026','2010265121752','2010355172524','2011073133259','2011177032512','2011271113734','2012004120508','2012088054726','2012179063303','2012277125453','2013011073258','2013098041711','2013131215648']
CONTROLS=[6444896,8120608,10027247,11768142,11497958,4138008,6497146,8424002,6106282,3642335,10604335,11415243,5977470,9002278]
EXCLUDE=[4472818,5514383,7517261,7747457,7908367]
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def ingest(name):
    p=META/name;m=json.loads(p.with_suffix(p.suffix+'.meta').read_bytes())
    b=gzip.decompress(p.read_bytes());assert hashlib.sha256(b).hexdigest()==m['sha256']
    if '.tsv'in name:
        rows=[v for v in b.splitlines()if v and not v.startswith(b'#')]
        return pd.read_csv(io.BytesIO(b'\n'.join([rows[0]]+rows[3:])),sep='\t',na_values=['',' '],skipinitialspace=True)
    return pd.read_csv(io.BytesIO(b),dtype={'st_quarters':str})
def assign(k,s):
    assert len(s)==17 and set(s)<=set('01'),(k,s)
    q=[j for j,x in enumerate(s,1)if x=='1']
    if len(q)<6:return '',''
    # Keep endpoint quarters in training. Require one reserve from every
    # occupied detector season for stars with a complete time series.
    count=4 if len(q)>=14 else (3 if len(q)>=10 else 2)
    rnd=np.random.default_rng(int(k)^183561227)
    pool=q[1:-1];hold=[]
    for j in range(count):
        def score(c):
            dist=min([abs(c-o) for o in hold]+[5])
            return .80*(dist>1)+.58*(c%4 not in {o%4 for o in hold})+.12*dist+rnd.uniform(0.,1.)
        c=max(pool,key=score);hold.append(c);pool.remove(c)
    assert not(set(q)-set(hold))&set(hold)
    return ' '.join(map(str,sorted(set(q)-set(hold)))), ' '.join(map(str,sorted(hold)))
def make():
    a=ingest('input.tsv.gz');b=ingest('output.tsv.gz')
    s=ingest('ks.csv.gz').rename(columns={'kepid':'KIC'})
    e=ingest('koi.csv.gz')
    x=b.merge(a,on='KIC',validate='1:1').merge(s,on='KIC',validate='1:1')
    print('joined',len(a),len(b),len(s),len(x),'missing controls',sorted(set(CONTROLS)-set(x.KIC)),flush=True)
    n=x.st_quarters.str.count('1')
    x['nq']=n
    x['nknown']=x.KIC.map(e.groupby('kepid').size()).fillna(0).astype(int)
    x['control']=x.KIC.isin(CONTROLS)
    print(x[x.control][['KIC','Rad','Teff','RUWE','Ncomp','nq','kepmag']].round(3).to_string(index=False))
    count=x.nknown
    good=(n>=9)&(x.dutycycle>.43)&(x.dataspan>=940)&(x.kepmag<17.4)&(x.GOF>.015)&(x.RUWE<1.45)&(x.Ncomp.fillna(0)==0)&(x.plx>4.*x.e_plx)&(x.rrmscdpp03p0>5)&x.Rad.between(.083,.84)&x.Mass.between(.07,1.1)&(x.Teff<4950)&(x.E_Rad/x.Rad<.27)
    x=x[(good|x.control)&~x.KIC.isin(EXCLUDE)].copy()
    x['lum']=10.**x.Lum
    for f,name in zip(hz_bound(x.Teff),['rv','rg','mg','em']):
        x['p'+name]=365.256*(x.lum/f)**.75/np.sqrt(x.Mass)
    x['hzmin']=np.maximum(3.05,x.prv*.876)
    x['hzmax']=np.minimum(392.,x.pem*1.09)
    x['td']=1.8149*x.Rad/x.Mass.pow(1/3)*x.prg.pow(1/3)
    x['d1']=1.e6/(109.076*x.Rad)**2
    x['z1']=x.d1/x.rrmscdpp03p0*np.sqrt((x.td/3)**.6*x.dutycycle*x.dataspan*.73/x.prg)*.92
    x['priority']=np.log(np.minimum(x.z1,30))+1.18*(x.nknown>0)+.48*(x.nknown>1)+.48*(x.Rad<.53)-.5*(x.Teff>4650)+.24*(x.kepmag<14.5)
    print('preliminary',len(x),x[['z1','prv','prg','pem']].describe().round(2).to_string(),flush=True)
    x=x[((x.z1>1.54)&(x.hzmin<285)&((x.Teff<=4550)|(x.nknown>0)|(x.z1>3.15)))|x.control].copy()
    x['train'],x['test']=zip(*(assign(q.KIC,q.st_quarters) for q in x.itertuples()))
    x=x[x.train!=''].copy()
    x=x.sort_values(['control','priority','KIC'],ascending=[False,False,True])
    assert x.KIC.is_unique and (x.hzmin<x.hzmax).all()
    print('allocated',len(x),'cool',sum(x.Teff<=3900),'known',sum(x.nknown>0),'trials',sum(~x.control),'allocated controls',sum(x.control),flush=True)
    a=e[e.kepid.isin(x.KIC)].copy()
    return x,a
def write():
    dest=LAB/'allocation.json'
    if dest.exists():raise RuntimeError('Cannot replace existing split')
    LAB.mkdir(exist_ok=True)
    x,a=make()
    x.to_csv(LAB/'roster.csv.gz',compression=dict(method='gzip',mtime=0),index=False)
    a.to_csv(LAB/'published.csv',index=False)
    files={n:hashf(LAB/n) for n in ['roster.csv.gz','published.csv','design.md']}
    meta={k:json.loads((META/(k+'.meta')).read_text()) for k in targets()}
    rec=dict(utc=stamp(),design_sha256=hashf(Path(__file__)),sources=meta,files=files,previously_opened=EXCLUDE,quarter_dates=DATES,control_ids=[int(i)for i in x[x.control].KIC],science_stars=int(sum(~x.control)),known_or_candidate_hosts=int(sum((x.nknown>0)&~x.control)),training=sum(len(a.split())for a in x.train),reserved=sum(len(a.split())for a in x.test))
    dest.write_text(json.dumps(rec,indent=2)+'\n')
    dest.with_suffix('.sha256').write_text(hashf(dest)+'  allocation.json\n')
    print(hashf(dest),rec['training'],rec['reserved'])
def verify():
    p=LAB/'allocation.json'
    assert hashf(p)==p.with_suffix('.sha256').read_text().split()[0]
    v=json.loads(p.read_text())
    for k,h in v['files'].items():assert hashf(LAB/k)==h
    return pd.read_csv(LAB/'roster.csv.gz',dtype={'train':str,'test':str,'st_quarters':str}),v
if __name__=='__main__':
    if '--write'in sys.argv:write()
    else:make()
