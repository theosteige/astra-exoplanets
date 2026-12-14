"""Cross-product triage of the frozen single-event shortlist."""
import sys,json
import numpy as np
import pandas as pd
from isolated_plan import BASE,PLAN,pin

def summarize(source):
 a=pd.read_csv(source);stars=pd.read_csv(BASE/'sample.csv')
 labels=['epic','campaign','sign','tc']
 rows=[]
 for k,v in a.groupby(labels):
  q=v.groupby('product')[['support','z','depth','chi','peakshare','flux_step','rejected']].median()
  b=dict(zip(labels,k));s=stars[stars.epic==k[0]].iloc[0]
  b['tid']=int(s.tid);b['duration_d']=float(v.duration.median())
  for tag in ['K2SFF','FCOR','PDC','SAP','strict']:
   for col in ['z','depth','chi','support','peakshare','flux_step']:
    b[f'{tag}_{col}']=q.loc[tag,col]if tag in q.index else np.nan
  use=q.drop(index='strict',errors='ignore')
  good=use[(use.support>.49)&(use.peakshare<.43)&(use.chi<2.7)]
  b['n']=len(use)
  b['agreement']=int((good.z>3.).sum())
  b['opposite']=int((use.z<-.5).sum())
  b['med']=use.z.median();b['floor']=use.z.min()
  b['rp']=np.sqrt(max(0.,use.depth.median())/s.depth1)
  b['depth_ratio']=use.depth.min()/max(1.,use.depth.max())
  b['lonely']=int((abs(a.tc-k[3])<.065).where(a.epic!=k[0],False).any())==0
  b['rank']=b['med']+.25*b['floor']-.5*(4.-b['agreement'])-.35*max(use.chi.max()-2.,0.)-2.*b['opposite']
  rows.append(b)
 out=pd.DataFrame(rows).sort_values('rank',ascending=False)
 return out
def run(path):
 z=summarize(path)
 for sign in [1,-1]:
  g=z[z.sign==sign]
  print('Sign',sign,len(g),'three good',sum(g.agreement>=3),'four good',sum(g.agreement>=4))
  print(g[['epic','tid','tc','rank','agreement','rp','K2SFF_z','FCOR_z','PDC_z','SAP_z','strict_z','depth_ratio']].head(9 if sign==1 else 4).round(2).to_string(index=False))
 if path==BASE/'checks.csv':
  keys={(v['epic'],v['campaign'],v['sign'],round(v['time'],5))for v in json.loads(PLAN.read_bytes())['cases']}
  seen={(v.epic,v.campaign,v.sign,round(v.tc,5)) for v in z.itertuples()}
  print('Missing measurements',len(keys-seen))
  pin(BASE/'summary.csv',z.to_csv(index=False,lineterminator='\n').encode())
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else BASE/'checks.csv')
