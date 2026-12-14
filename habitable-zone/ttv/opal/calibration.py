"""Truncated, already-spent positive controls and flux inversions. No new observations."""
from evidence import *
import filtering
def route(row,root):
 k=int(row['KIC']);folder=BASE/'cal_data';name=row['name']
 P,E,d=map(float,[row['P'],row['E'],row['hours']]);d/=24.
 command=load(root/'cal_scan'/(row['tag']+'.json'))
 assert command['KIC']==k and command['nquarters']==3
 assert [z['q']for z,*_ in loaded(k,folder)]==list(map(int,row['first'].split()))
 assert [z['q']for z,*_ in loaded(k,folder,True)]==[int(row['last'])]
 def reflected(i,disk):
  for z,t,s,p in loaded(i,disk):yield z,t,2.*np.median(s)-s,2.*np.median(p)-p
 def final(i,disk):yield from loaded(i,disk,True)
 try:
  filtering.loaded=reflected
  alt=detect(row,folder,rich=True,unmask=name)
  filtering.loaded=final
  ret=prepare(k,folder,unmask=name)
 finally:filtering.loaded=loaded
 assert len(ret)==1 and int(row['last'])==ret[0][0]['q']
 def match(u):
  return abs(u['P']/P-1.)*command['span']<d and abs(residual(u['E'],P,E))<d
 def rank(seq):return next((i+1 for i,x in enumerate(seq)if match(x)),None)
 winner=command['dip'][0]if command['dip']else None
 return dict(KIC=k,name=name,quarters=row['first'],retrospective=row['last'],positive=rank(command['dip']),bright=rank(command['bright']),inverted=rank(alt['bright']),negative=rank(alt['dip']),winner=winner,fixed=measure(observations(ret,dict(P=P,E=E,d=d,sign=1))),forecast=measure(observations(ret,winner))if winner else None)
def run(root):
 trials=[route(v,root)for v in rows(BASE/'controls.csv')]
 for z in trials:
  print(z['name'],z['positive'],z['inverted'],'catalog',round(z['fixed'].get('nominal',0),2),'blind',round((z['forecast']or{}).get('nominal',0),2))
 atomic(root/'calibration.json',(json.dumps(trials,indent=1,allow_nan=False)+'\n').encode())
if __name__=='__main__':run(Path(os.environ.get('OPAL_ROOT',str(BASE))))
