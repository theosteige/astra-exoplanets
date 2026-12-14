"""Summarize registered recovery on discovery visits only."""
from evidence import *
def run(root):
 out=[]
 for ref in rows(BASE/'controls.csv'):
  k=int(ref['kepid']);name=ref['kepler_name'];tag=ref['kepoi_name']
  data=prepare(k,root/'derived',unmask=name)
  state=load(root/f'cal_scan/{tag}.json')
  assert state['name']==name and state['tag']==tag and state['KIC']==k
  p,e,d=[float(ref['koi_'+a])for a in ('period','time0bk','duration')];d/=24.
  u=dict(P=p,E=e,d=d,sign=1)
  fit=measure(observations(data,u));bright=measure(observations(data,dict(u,sign=-1)))
  record=dict(kic=k,control=name,tag=tag,period=p,duration_h=d*24,expected_ppm=float(ref['koi_depth']),refit=fit,mirror=bright)
  for t in ['dip','bright']:
   ranks=[i+1 for i,y in enumerate(state[t])if abs(y['P']/p-1.)*state['span']<d and abs(residual(y['E'],p,e))<d]
   assert (min(ranks)if ranks else None)==state['rank_'+t]
   record[t]=[dict(rank=r,p=state[t][r-1]['P'],phase_min=residual(state[t][r-1]['E'],p,e)*1440.,S=state[t][r-1]['z'])for r in ranks]
  out.append(record)
  print(name,'events',fit['events'],'z',round(fit.get('nominal',0.),2),'SAP',round(fit.get('sap_z',0.),2),'rank',state['rank_dip'],'inverse',state['rank_bright'])
 data=dict(controls=out);inj=[]
 for v in load(BASE/'injection_plan.json')['plans']:
  path=root/f"injected/{v['KIC']}.json"
  q=load(path)
  assert q['KIC']==v['KIC']and q['photometry']==load(root/f"derived/{v['KIC']}.json")['array_sha256']
  assert [z['sign']for z in q['results']]==[1,-1]
  ranks=[(z['hit']or{}).get('rank')for z in q['results']]
  inj.append(dict(KIC=v['KIC'],Rp=v['Rp'],expected_sn=v['nominal'],ranks=ranks))
 data['injections']=inj
 for rp in [1.,1.6,2.4]:
  u=[w for w in inj if w['Rp']==rp];assert len(u)==(4 if rp==2.4 else 3)
  print(rp,*[sum(w['ranks'][i]is not None for w in u)for i in range(2)],'of',len(u))
 (root/'positive.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':run(Path(os.environ.get('GAP_ROOT',str(BASE))))
