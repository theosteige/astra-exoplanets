"""Time coverage and conditional depth scale from the published calendar and aggregate noise estimates."""
from design import *
from engine import *
def run():
 stars=index('roster.csv');opts=index('design.csv');c={int(x['q']):x for x in rows(D/'calendar.csv')}
 au=[];catalog=rows(D/'masks.csv')
 for k,t in stars.items():
  if t['science']!='1':continue
  low,high=map(float,[t['pmin'], t['pmax']]);v=opts[k];T,R,M=map(float,[t['T'],t['R'],t['M']])
  phase=(np.arange(512,dtype=float)+.5)/512
  ratios=[float(o)for o in t['periods'].split()];a=max(ratios)
  clock=[(float(f['period']),float(f['epoch']),float(f['halfwidth_days']))for f in catalog if f['kepid']==k]
  # Test geometry conditional on a circular orbit and a nominal 0.5 impact parameter.
  for typ,lo,hi in [('all',low,high),('inside',low,min(high,a/1.22)),('outside',max(low,1.22*a),high)]:
   if hi<=lo:continue
   p=np.geomspace(lo,hi,240);P=p[:,None]
   keep=np.all([np.maximum(p/q,q/p)>=1.22-1e-14 for q in ratios],axis=0)
   if not np.any(keep):continue
   p=p[keep];P=p[:,None];Dhr=1.816*R*(P/M)**(1/3)*.866
   noise=np.exp(np.interp(np.log(Dhr),np.log([1.5,3.,6.,12.]),np.log(np.array([v['rrmscdpp01p5'],v['rrmscdpp03p0'],v['rrmscdpp06p0'],v['rrmscdpp12p0']],float))))
   counts=[]
   def calendar(role):
    cs=[]
    for q in map(int,t[role].split()):
     x,y=map(float,[c[q]['start'],c[q]['end']]);x+=.65;y-=.65
     z=P*(np.ceil(x/P-phase)+phase)
     n=np.zeros_like(z,dtype=int)
     for i in range(int((y-x)/p.min())+1):
      tick=z+i*P
      ok=tick<y
      for per,e,h in clock:ok&=abs((tick-e+.5*per)%per-.5*per)>h+.35*Dhr/24.
      n+=ok
     cs.append(n)
    a=np.stack(cs);return np.sum(a,axis=0),np.sum(a>0,axis=0)
   n,qn=calendar('train');m,qm=calendar('test')
   live=(n>=4)&(qn>=3)&(m>=3)&(qm>=2)
   z=.72e6*(.0091577/R)**2/noise
   ratio=np.sqrt(np.maximum(7.3/(z*np.sqrt(np.maximum(1,n))),4.65/(z*np.sqrt(np.maximum(1,m)))))
   au.append(dict(KIC=k,typ=typ,p_lo=lo,p_hi=hi,placeable=float(np.mean(live)),expected_r16=float(np.mean(live&(ratio<=1.6))),expected_r25=float(np.mean(live&(ratio<=2.5))),unseen_timing=int(t['tess_flag'])==0))
 save(D/'opportunity.csv',au)
 print('Opportunity',len(au))
 for z in au:
  if z['typ']=='inside':print(z)
if __name__=='__main__':run()
