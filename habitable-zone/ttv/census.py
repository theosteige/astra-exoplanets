"""Science feasibility on stellar models and KOI metadata. Individual transit times not used."""
from catalogs import *
from scipy.spatial import cKDTree
import numpy as np
REFS=Path('../refs/kepler')
FIRST=Path('../astra-exoplanets/habitable-zone/kepler/roster.csv.gz')
EARLY=[4472818,5514383,7517261,7747457,7908367]
CONTROL={137:'Kepler-18',142:'Kepler-88',152:'Kepler-79',250:'Kepler-26',277:'Kepler-36',377:'Kepler-9',620:'Kepler-51',872:'Kepler-46',935:'Kepler-31',314:'Kepler-138',806:'Kepler-30',500:'Kepler-80',248:'Kepler-49'}
C=np.array([[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15],
 [1.107,1.332e-4,1.58e-8,-8.308e-12,-1.931e-15],
 [.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16],
 [.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]])
def hz(T,L,M):
 f=C@(np.asarray(T,dtype=float)[None,:]-5780.)**np.arange(5)[:,None]
 return 365.256*(np.asarray(L)[None,:]/f)**.75/np.sqrt(np.asarray(M)[None,:])
def xyz(ra,dec):
 r,d=np.radians(ra),np.radians(dec)
 return np.column_stack([np.cos(r)*np.cos(d),np.sin(r)*np.cos(d),np.sin(d)])
def readcat(n):
 p=REFS/n;b=gzip.decompress(p.read_bytes()); assert sha(b)==load(str(p)+'.meta')['sha256']
 if '.tsv'in n:
  b=b'\n'.join(v for v in b.splitlines()if v and not v.startswith(b'#'))
  return pd.read_csv(io.BytesIO(b),sep='\t',na_values=['',' '],skipinitialspace=True,skiprows=[1,2])
 return pd.read_csv(io.BytesIO(b))
def guards(g):
 q=xyz(g.ra,g.dec);hits=[];tags={}
 def add(p,tag='other',r='ra',d='dec'):
  p=Path(p)
  if p.suffix=='.json':data=pd.DataFrame(load(p))[[r,d]]
  else:data=pd.read_csv(p,usecols=[r,d])
  data=data.dropna(); v=xyz(data[r],data[d]);assert np.isfinite(v).all()
  sep=2*np.arcsin(cKDTree(v).query(q)[0]/2)*206264.806
  g[tag]=np.minimum(g.get(tag,np.inf),sep)
  tags[str(p)]=dict(sha256=digest(p),rows=len(data),tag=tag)
 add(FIRST,'kepler')
 add('../survey/hybrid/stars.csv.gz','tess','ra16','dec16')
 for fn in ('ffi/cohort.csv','ffi2/roster.csv','outer/target_list.csv','outer/cheops/matched.csv','outer/cheops/hosts.csv','outer/mearth/stars.csv.gz','outer/kbridge/stars.csv','outer/kbridge/eligible.csv','ffi/EXCLUSIONS.csv','ffi/field_supplement.csv'):
  add('../'+fn,'tess_only' if fn in ('ffi/cohort.csv','ffi2/roster.csv','outer/target_list.csv','ffi/EXCLUSIONS.csv','ffi/field_supplement.csv') else 'other')
 for n in ('','external/','blocked/','latek/','nearby/'):add('../k2/design/'+n+'sample.csv')
 add('../astra-exoplanets/habitable-zone/reports/epic212609826/fields.json')
 add('../k2/findings/secondary/212609826/combined/detector_controls.csv')
 extra=xyz([350.40604,130.026779,199.67312,43.2537],[17.29039,19.092878,-10.36740,16.85])
 g['other']=np.minimum(g.other,2*np.arcsin(cKDTree(extra).query(q)[0]/2)*206264.806)
 raw=readcat('ks.csv.gz');e=raw[raw.kepid.isin(EARLY)]
 assert len(e)==len(EARLY)
 g['kepler']=np.minimum(g.kepler,2*np.arcsin(cKDTree(xyz(e.ra,e.dec)).query(q)[0]/2)*206264.806)
 prior=pd.read_csv(FIRST,usecols=['KIC'])
 g['old_kic']=g.KIC.isin(set(prior.KIC)|set(EARLY))
 g['minsep']=g[['other','tess','kepler','tess_only']].min(axis=1)
 g['clear']=~g.old_kic&(g.kepler>60)&(g.other>315)
 save(P/'guards.json',tags)
def run():
 k=readcat('koi.csv.gz').rename(columns={'kepid':'KIC'})
 k['KOI']=k.kepoi_name.str[1:].astype(float)
 k['num']=k.KOI.astype(int)
 k['control']=k.num.map(CONTROL).fillna('')
 h=read('holczer2');j=read('kane2')
 for v in [h,j]:
  for x in v.columns:
   if x!='V':v[x]=pd.to_numeric(v[x],errors='coerce')
 k=k[k.koi_disposition!='FALSE POSITIVE'].merge(h,how='left',on=['KIC','KOI'],validate='1:1').merge(j,how='left',on=['KIC','KOI'],validate='1:1')
 k['ntimes']=k.Nt.fillna(0).astype(int)
 k['npl']=k.groupby('KIC').KIC.transform('size')
 k['nclocks']=k.Nt.notna().groupby(k.KIC).transform('sum')
 k=k[((k.npl>1)|(k.control!=''))&(k.nclocks>0)].copy()
 ks=readcat('ks.csv.gz').rename(columns={'kepid':'KIC'})
 b=readcat('output.tsv.gz');a=readcat('input.tsv.gz')
 stars=ks[ks.KIC.isin(k.KIC)].copy().merge(b,how='left',on='KIC',validate='1:1').merge(a[['KIC','RUWE','Ncomp']],how='left',on='KIC',validate='1:1')
 stars['stellar_source']=np.where(stars.Teff.isna(),'DR25 proxy','Berger2020')
 stars['T']=stars.Teff.fillna(stars.teff);stars['M']=stars.Mass.fillna(stars.mass)
 stars['L']=(10**stars.Lum).fillna((stars.teff/5772.)**4*stars.radius**2)
 stars['R']=stars.Rad.fillna(stars.radius)
 stars['P_in'],stars['P_rg'],stars['P_mg'],stars['P_out']=hz(stars['T'],stars.L,stars.M)
 guards(stars)
 d=k.merge(stars,how='left',on='KIC',validate='m:1')
 d['hz_ratio']=d.P_in/d.koi_period
 d['eligible']=d['T'].between(2600,5400)&(d.R<1.0)&(d.npl>=2)&(d.nclocks>=1)
 d['focus']=d['eligible']&d.clear
 d.to_csv(P/'all_koi.csv',index=False)
 print('Counts by T, nplanets>=2 with timing',flush=True)
 v=d[d.npl>=2].drop_duplicates('KIC')
 for t in (4000,4600,5000,5200,5400,6000,7200):
  y=v[v['T']<=t]
  c=d[(d['T']<=t)&d.clear&(d.npl>=2)&(d.ntimes>=8)&(d.hz_ratio<=2.7)]
  print(t,'total',len(y),'no older KIC',sum(~y.old_kic),'all clear',sum(y.clear),'2 clocks',sum(y.clear&(y.nclocks>=2)),'strong subset',c.KIC.nunique())
 keys=['num','kepler_name','KIC','npl','nclocks','clear','minsep','old_kic','T','R','P_in','P_out','koi_period','ntimes','SNR','V','OvRat']
 print(d[d.control!=''].drop_duplicates('KIC')[keys].round(2).to_string(index=False))
 y=d[d.focus&(d.ntimes>=6)].sort_values('hz_ratio').drop_duplicates('KIC')
 print('focus',len(y));print(y.head(17)[keys].round(2).to_string(index=False))
if __name__=='__main__':run()
