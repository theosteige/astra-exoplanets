"""Postselection stress test using only spent discovery events. No independent p-value."""
from evidence import *
from timing_check import branch
from design import save
def run(root=BASE):
 row,u,mt=branch();key=int(row['KIC']);data=prepare(key,root/'derived')
 x=np.array([v['n']for v in mt['events']]);w=2.*np.pi*(u['P']/u['inner']-2.)
 shift=u['A']*np.sin(w*x)+u['B']*np.cos(w*x)
 slope,base=np.polyfit(x,shift,1)
 out=[]
 for a in (0.,.045,.10,.25,.50,.75,1.):
  # Preserve the best straight-line component at these 12 cycles while scaling only deviations.
  # The synthetic frequency stays fixed as the linear component changes.
  per=float(u['P']+(1.-a)*slope)
  trial=dict(u,E=float(u['E']+(1.-a)*base),P=per,A=a*u['A'],B=a*u['B'],inner=per/u['P']*u['inner'])
  for sign in (1,-1):
   y=dict(trial,sign=sign);result=observations(data,y);s=measure(result)
   g=dict(scale=a,sign=sign,minutes=1440*math.hypot(y['A'],y['B']),hours=24*y['d'],P=y['P'],E=y['E'],events=s['events'],nominal=s['nominal'],sap=s['sap_z'],robust=s['safe_z'],loo=s['loo'],loq=s['loq'])
   out.append(g)
   if sign==1:print(a,*[round(g[z],4)for z in ['minutes','nominal','sap','robust','loo','loq']])
 for a,b in zip(out[::2],out[1::2]):assert abs(a['nominal']+b['nominal'])<1.e-7
 assert abs(out[-2]['nominal']-mt['fit']['nominal'])<1.e-8
 save(root/'phase_check.csv',out)
if __name__=='__main__':run()
