"""Freeze whole campaigns before any science-star flux reads. Metadata access only."""
from catalogue import *
import csv,io,re,pandas as pd,numpy as np
F=Path('design');F.mkdir(exist_ok=True)
CONTROLS={211579112:'K2-332 b',212154564:'K2-124 b',211331236:'K2-117 b/c',211916756:'K2-95 b',212072539:'K2-343 b/c',201465501:'K2-9 b',201912552:'K2-18 b',206209135:'K2-72 e',247887989:'K2-133 e',201367065:'K2-3 d',210693462:'K2-288 B b',210897587:'K2-155 d'}
def hz(teff):
 # Kopparapu et al. 2014, Table 1. Inner and outer optimistic, runaway and maximum greenhouse
 C=np.array([[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15],[1.107,1.332e-4,1.58e-8,-8.308e-12,-1.931e-15],[.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16],[.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]])
 return np.polynomial.polynomial.polyval(np.asarray(teff)-5780.,C.T)
def split(ss):
 # One untouched campaign per repeat star, preferentially the intermediate epoch.
 if len(ss)==1:return ss,''
 j=(len(ss)//2 if len(ss)>2 else 1)
 return ss[:j]+ss[j+1:],str(ss[j])
def catalogue_data():
 obtain();get_hu();xmatch()
 hints={p.name[:-5]:json.loads(p.read_text())for p in [ARCH/'nasa_k2.csv.json',ARCH/'hu.tsv.json',ARCH/'k2ticxmatch_20210831.csv.gz.json']}
 x=pd.read_csv(ARCH/'nasa_k2.csv',low_memory=False)
 x=x[x.epic_number.astype(str).str.fullmatch('[0-9]{9}')&x.k2_campaign_str.isin([1,2,3,4,5,6,7,8,10,11,12,13,14,15,16,17,18])].copy()
 x['epic']=x.epic_number.astype(int);x['camp']=x.k2_campaign_str.astype(int)
 x=x.sort_values(['epic','camp']).drop_duplicates(['epic','camp'])
 rep=x.groupby('epic').size()
 epics=rep[rep>=2].index.union(CONTROLS.keys())
 z=x[x.epic.isin(epics)]
 q=z.groupby('epic').first()
 q['camps']=z.groupby('epic').camp.agg(list)
 q['count']=q.camps.map(len)
 hu=pd.read_csv(ARCH/'hu.tsv',sep='\t',comment='#',dtype=str,low_memory=False)
 hu=hu.loc[hu.EPIC.str.strip().str.fullmatch('[0-9]{9}').fillna(False)].copy()
 for c in hu.columns:
  hu[c]=hu[c].str.strip()
  if c not in ('SpT','Gaia'):hu[c]=pd.to_numeric(hu[c],errors='coerce')
 hu=hu.drop_duplicates('EPIC').set_index('EPIC')
 q=q.join(hu)
 tic=pd.read_csv(ARCH/'k2ticxmatch_20210831.csv.gz',usecols=['tid','epic','ra','dec','notes'],low_memory=False)
 tic=tic[tic.epic.isin(epics)].drop_duplicates(['epic','tid'])
 q=q.join(tic.drop_duplicates('epic').set_index('epic'))
 q['ntic']=tic.groupby('epic').tid.nunique()
 p,hints['k2pandc.csv']=catalog()
 k=pd.read_csv(p,low_memory=False)
 k['epic']=pd.to_numeric(k.epic_hostname.str.extract(r'(\d{9})')[0],errors='coerce')
 k=k[k.epic.isin(epics)].copy()
 k.epic=k.epic.astype(int)
 k=k.sort_values(['epic','default_flag','disc_year'],ascending=[True,False,False])
 q['known']=q.index.isin(k.epic)
 q['control']=q.index.to_series().map(CONTROLS).fillna('')
 return q,k,hints
def select():
 q,k,hints=catalogue_data()
 q['mag']=q.k2_kepmag.fillna(q.Kpmag)
 q['r']=q.Rstar.fillna(q.k2_rad)
 q['mass']=q.Mstar.where(q.Mstar.between(.075,.85)).fillna(q.k2_mass).fillna(q.r).clip(.075,.85)
 q['t']=q.Teff.fillna(q.k2_teff)
 q['origin']=np.where(q.Rstar.notna(),'HU','EPIC')
 q['tid']=q.tid.astype('Int64')
 q.loc[q.k2_mass.isna()&q.mass.isna(),'mass']=.3
 # Permit published stars when HU estimates are absent or biased, retaining stellar priors for controls only.
 for i in q[q.control!=''].index:
  s=k.loc[k.epic==i].iloc[0]
  for y,v in [('t','st_teff'),('r','st_rad'),('mass','st_mass')]:
   if pd.notna(s[v]):q.loc[i,y]=s[v]
  q.loc[i,'origin']='K2PANDC'
 # rank chiefly by small-planet depth relative to noise and number of predicted transits
 physical=(q.r.between(.078,.635)&q.mass.between(.075,.75)&q.t.between(2600,4130)&q.mag.between(8.5,18.6)&(q.mag-q.k2_kmag>2.25))
 x=q[(physical&(q['count']>1))|(q.control!='')].copy()
 x['lum']=x.r**2*(x.t/5772.)**4
 for z,tag in zip(hz(x.t),['rv','rg','mg','em']):x['p'+tag]=365.256*(x.lum/z)**.75/x.mass**.5
 x['dur_h']=1.815*x.r*(x.prg/x.mass)**(1/3)
 x['pmin']=np.maximum(1.8,x.prv*.67)
 x['pmax']=np.minimum(x.pem*1.28,np.where(x['count']>=3,160,75))
 x['train']=x.camps.map(lambda v:' '.join(map(str,split(v)[0])))
 x['test']=x.camps.map(lambda v:split(v)[1])
 x['all']=x.camps.map(lambda v:' '.join(map(str,v)))
 x['depth1']=1.e6/(x.r*109.076)**2
 x['snr1']=x.depth1/np.hypot(90.,120*10**(.24*(x.mag-12)))*np.sqrt(x.dur_h/.49*65/x.prg*np.maximum(1,x['count']-1))
 x['score']=np.log(x.snr1.clip(.1,50))+.92*(x['count']>=3)+1.9*x.known+100*(x.control!='')+.31*(x.origin=='HU')
 x=x.sort_values(['score','epic'],ascending=[False,True]).reset_index()
 print(x.shape,x.groupby(['count','known','origin']).snr1.agg(['median','size']))
 print(x.groupby('all').agg({'r':['median','size'],'snr1':['median',lambda z:sum(z>4)]}))
 print('SNR',x.snr1.quantile([.1,.5,.8,.9,.99]))
 x=x['epic tid ntic Gaia tm_name ra dec rastr decstr all train test count known control origin t r mass mag Teff e_Teff Rstar e_Rstar Mstar e_Mstar Dist e_Dist KsMag lum prv prg pmg pem dur_h pmin pmax depth1 snr1 score'.split()]
 assert not x[['pmin','pmax','dur_h']].isna().any().any()
 assert not any(str(i.test) in i.train.split() for i in x.itertuples())
 k=k[k.epic.isin(x.epic)]['epic pl_name epic_candname hostname tic_id disposition default_flag disc_year pl_orbper pl_tranmid pl_trandur pl_rade'.split()]
 print(x.head(15)[['epic','control','tid','train','test','mag','r','mass','prv','pmax','snr1']].round(3).to_string(index=False))
 data={'sample.csv':x.to_csv(index=False,lineterminator='\n').encode(),'history.csv':k.to_csv(index=False,lineterminator='\n').encode()}
 lock=F/'split.json'
 if lock.exists():
  old=json.loads(lock.read_text());assert old['files']=={a:sha(b)for a,b in data.items()},'Input revision, preserve original split.'
  print('existing design files reproduced');return
 for a,b in data.items():(F/a).write_bytes(b)
 info=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sources=hints,files={a:sha(b)for a,b in data.items()},n=len(x),eligible=int((x.control=='').sum()),positive=int((x.control!='').sum()),policy='Search signed K2SFF on whole train campaigns, reserve test for sealed forecasts. C5 K2-332 b known positive control checked for data format before splitting, no science curves accessed.')
 lock.write_text(json.dumps(info,indent=2)+'\n');print(sha(lock.read_bytes()))
if __name__=='__main__':select()
