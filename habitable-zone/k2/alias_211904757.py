"""Compare the 2016 single event with the new 26.67-day signal.

The C5+C18 alias was rejected on discovery data. The new comparison uses
all K2 campaigns and cannot revise that prior decision or the locked test.
"""
from clock_211904757 import *
PAST=2318.29
OLD=np.array([2318.291822875,44.41756094833334,.1695020650781522,.13,1019.9319322489602])
def common(w):return weighted([q for q in w if q['support']>.40 and q['n']>=2])
def main():
 x=drawtable();e,p,d,g,h=np.median(x,axis=0)
 records=[];summary=[];alternatives=[]
 for key in ('FCOR','K2SFF','PDC'):
  s=seq(merged()[key])
  for name,params in [('old_alias',OLD),('same_period_old_time',[PAST,p,OLD[2],OLD[3],OLD[4]]),
                ('same_period_old_time_narrow',[PAST,p,d,g,h]),('reported_period',[e,p,d,g,h])]:
   a,b,c,l,k=params
   v=dict(first=a,period=b,last=a+43*b,duration=c,sign=1)
   w=event_windows(s,v,degree=1,bound=4.,preserve=False)
   ev=depths(w,params)
   for q in ev:
    q.update(nearest_new_days=float(phase(q['tc'],p,e)),nearest_reported_days=q['tc']-PAST)
    records.append(dict(source=key,hypothesis=name,**q))
   for cut in ['all','omit_single','omit_overlap']:
    z=[r for r in ev if cut=='all' or (cut=='omit_single' and abs(r['nearest_reported_days'])>1.)or(cut=='omit_overlap' and abs(r['nearest_new_days'])>.35 and abs(r['nearest_reported_days'])>1.)]
    if not z:continue
    a=common(z);summary.append(dict(source=key,hypothesis=name,cut=cut,**a))
    if key=='FCOR':print(name,cut,a['n'],'z',round(a['z'],2)if a['z']is not None else None,'depth',a['depth'],'se',a['err'],flush=True)
  for divisor in range(2,45):
   period=p/divisor
   gap=abs(float(phase(PAST,period,e)))
   if gap>.16:continue
   v=dict(first=e,period=period,last=e+43.*p,duration=d,sign=1)
   w=event_windows(s,v,degree=1,bound=3.,preserve=False,exclude=divisor)
   ev=depths(w,[e,period,d,g,h]);ev=[r for r in ev if abs(r['tc']-PAST)>.30]
   a=common(ev)
   alternatives.append(dict(source=key,divisor=divisor,period_d=period,old_miss_days=gap,**a))
 save(ROOT/'eclipse/single_events.csv',records)
 save(ROOT/'eclipse/single_summary.csv',summary)
 if alternatives:save(ROOT/'eclipse/single_subharmonics.csv',alternatives)
if __name__=='__main__':main()
