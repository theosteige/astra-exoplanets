"""Discovery-only stability checks across alternative extraction and symmetric controls."""
from pathlib import Path
import json,numpy as np,pandas as pd,sys,gzip
Z=Path(__file__).resolve().parent
def calendar():
 with gzip.open(Z/'receipts.jsonl.gz','rt')as f:rows=[v for line in f for v in json.loads(line)['sources']]
 d=pd.DataFrame(rows)
 return d.groupby('q').agg(start=('TSTART','median'),end=('TSTOP','median'))
def load(scan='evidence'):
 e=pd.read_csv(Z/(scan+'.csv.gz'))
 m=pd.read_csv(Z/'roster.csv',dtype={'source_id':str,'dr4':str,'TIC':str})
 m['index']=np.arange(1,len(m)+1)
 e=e.merge(m,on=['index','KIC','category'],validate='m:1').copy()
 e['hzmin']=e[['rv','venus']].max(axis=1)
 e['hzmax']=e[['em','mars']].min(axis=1)
 e['interior']=e.P.between(e.hzmin,e.hzmax)
 e['dratio']=e.hours/(1.8149*e.R*np.cbrt(e.P/e.M))
 e['brightpeak']=e.KIC.map(e[e.sign==-1].groupby('KIC')['rank'].max())
 e['dippeak']=e.KIC.map(e[e.sign==1].groupby('KIC')['rank'].max())
 e['contrast']=e['rank']-np.where(e.sign==1,e.brightpeak,e.dippeak)
 # SAP can be severely diluted by bright neighbors, so it contributes only
 # a small positive reward. Results from both apertures remain available.
 e['floor']=e[['safe_z','nominal','loq','leave_z','rank']].min(axis=1,skipna=False)
 e['stable']=e['rank'].clip(upper=9.)*.23+e.floor*.38+e.safe_z.clip(upper=9.)*.32+e.sap_z.clip(upper=9.)*.07
 e['balanced']=e['stable']-.5*np.maximum(0.,abs(e.oddeven)-1.8)-.75*np.maximum(0.,e.dratio-1.2)-.5*np.maximum(0.,.4-e.dratio)
 c=calendar();hp=np.zeros(len(e),int);hd=np.zeros(len(e),int)
 for q,w in c.iterrows():
  seen=e.test.str.split().apply(lambda t:str(q)in t)
  hit=(np.floor((w.end-e.E)/e.P)-np.ceil((w.start-e.E)/e.P)+1).clip(lower=0).astype(int)
  hp+=np.where(seen,hit,0);hd+=np.where(seen&(hit>0),1,0)
 e['held_events']=hp;e['held_quarters']=hd
 e['forecast_proxy']=np.minimum(e['rank'],e.safe_z)*np.sqrt(.82*hp/np.maximum(1.,e.events))
 return e
def shortlist(e):
 return e[(e.category!='control')&(e.KIC!=6146676)&(e.held_events>=2)&e.interior&e.rp.between(.28,2.68)&e.dratio.between(.3,1.4)&(e.events>=4)&(e.quarters>=3)&(e.neff>=3.)&(abs(e.oddeven)<3.0)&e.tce.isna()].sort_values('balanced',ascending=False)
def report(e):
 print('All signs',len(e))
 s=shortlist(e)
 cols='KIC choice sign P dratio hours rp rank nominal safe_z sap_z loq oddeven events positive held_events forecast_proxy balanced contrast'.split()
 for sign in [1,-1]:
  w=s[s.sign==sign].drop_duplicates('KIC')
  print('Counts',sign,len(w),[(f,int(sum(w.balanced>=f)))for f in [5.5,5.8,6,6.25,6.5,6.75,7.]])
  print(w[cols].head(10 if sign==1 else 5).round(2).to_string(index=False))
if __name__=='__main__':
 key=sys.argv[1]if len(sys.argv)>1 else 'evidence';e=load(key)
 report(e);shortlist(e).to_csv(Z/(key+'_short.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
