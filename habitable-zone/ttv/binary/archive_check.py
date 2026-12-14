"""Check public Lissauer et al. 2024 clock drift and anchor classifications without time series."""
from design import *
def run(s=None,m=None):
 if s is None:s=index('roster.csv')
 if m is None:m=[r for r in rows(D/'masks.csv')if r['source']!='ARCH']
 a=rows(D/'static/KeplerARCH_20231117.csv');out=[]
 for t in a:
  if t['KIC'] not in s or float(t['Period'])<=0:continue
  p=float(t['Period']);e=float(t['Epoch'])+67.
  v=min((v for v in m if v['kepid']==t['KIC']),key=lambda u:abs(float(u['period'])-p))
  p0=float(v['period']);cycles=range(math.ceil((120-e)/p),math.floor((1600-e)/p)+1)
  delta=max([abs((e+b*p-float(v['epoch'])+.5*p0)%p0-.5*p0)for b in cycles]+[0.])
  match=abs(p0/p-1.)<.001
  row=dict(KIC=t['KIC'],designation=t['KOI'],period=p,epochBKJD=e,disposition=t['Disposition'],ttv=t['TTVflag'],duration=float(t['tdur']),ref=v['label'],match=int(match),maxdt_h=delta*24.,mask_fraction=delta/float(v['halfwidth_days']))
  if not match or row['mask_fraction']>.4:print(row)
  out.append(row)
 print('compared',len(out),len(set(v['KIC']for v in out)));save(D/'arch_match.csv',out)
if __name__=='__main__':run()
