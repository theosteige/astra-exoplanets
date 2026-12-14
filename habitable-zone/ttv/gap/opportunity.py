"""Design-phase checks based on approximate public calendar coverage alone."""
from family import *
from math import floor
def possible(root=D):
 cal={int(v['q']):(float(v['start']),float(v['end']))for v in rows(root/'calendar.csv')}
 result=[]
 for k,g in family(root).items():
  for obj in g:
   p,e,d=obj['prediction']['nominal']
   visits=[int(v['quarter'])for v in obj['test']]
   starts=[cal[q]for q in visits]
   def assess(N):
    num=0
    for j in range(N):
     dt=((j+.5)/N-.5)*p
     if abs(dt)<5.5*d:continue
     counts=[floor((end-e-dt)/p)-floor((start-e-dt)/p)for start,end in starts]
     num+=sum(counts)>=obj['minimum']['n']and sum(q>0 for q in counts)>=obj['minimum']['q']
    return num
   n=phase_trials(obj)
   thin=assess(16384)if obj['eligible']else None
   accepted=assess(n)
   result.append(dict(KIC=k,choice=obj['choice'],label=obj['label'],period=p,epoch=e,duration_hours=24*d,Q=' '.join(map(str,visits)),min_n=obj['minimum']['n'],min_q=obj['minimum']['q'],initial16384=thin if thin is not None else '',offsets=n,covered_approx=accepted))
 return result
if __name__=='__main__':
 data=possible()
 if sys.argv[1:]==['write']:table(D/'opportunity.csv',data)
 else:assert rows(D/'opportunity.csv')==[{k:str(v)for k,v in r.items()}for r in data]
 for v in data:print(v['KIC'],v['choice'],v['offsets'],v['covered_approx'])
