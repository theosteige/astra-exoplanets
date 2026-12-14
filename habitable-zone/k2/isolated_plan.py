"""Pin exploratory dimming and brightening peaks before correction stress tests."""
import json,pandas as pd
from isolated_scan import BASE,sha,LOCK,SPLIT,sample,roster,pin
from acquire import stamp
PLAN=BASE/'checks.json'
def selected():
 a=pd.read_csv(BASE/'leaders.csv').groupby('sign').head(20)
 p=pd.read_csv(BASE/'pairs.csv').query('score2>6')
 out={}
 def put(k,e,c,s,t,d,r):
  star=sample().get(e,roster().get(e))
  if c not in star.train or c in star.test or c==17 or e in (212563850,212563954,247458708):raise ValueError('not discovery')
  out[e,c,s,t]=dict(epic=e,campaign=c,sign=s,time=t,duration=d,rp=r,source=k)
 for v in a.itertuples():put('leader',v.epic,v.campaign,v.sign,v.tc,v.duration_d,v.rp)
 for v in p.itertuples():
  for k in ('x','y'):put('pair',v.epic,getattr(v,'campaign_'+k),v.sign,getattr(v,'tc_'+k),getattr(v,'duration_d_'+k),getattr(v,'rp_'+k))
 return [out[k]for k in sorted(out)]
def plan():
 vals=selected()
 files={str(f):sha(f.read_bytes())for f in sorted(BASE.glob('*.csv'))if f.stem in ('sample','audit','peaks','leaders','pairs')}
 utc=json.loads(PLAN.read_bytes())['utc']if PLAN.exists()else stamp()
 a=dict(utc=utc,split=LOCK,latek=SPLIT,files=files,cases=vals,scope='Original discovery events only. Top 20 distinct targets per sign and every pair with score above 6. Compare signed depths and fitted profiles in K2SFF, PDCSAP, FCOR and SAP with local pointing decorrelation. These are exploratory checks on identical exposures. No independent test data.')
 pin(PLAN,(json.dumps(a,indent=2)+'\n').encode())
 print(len(vals),len({x['epic']for x in vals}),len({(x['epic'],x['campaign'])for x in vals}),sha(PLAN.read_bytes()))
if __name__=='__main__':plan()
