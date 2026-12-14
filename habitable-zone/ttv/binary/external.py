"""Explicit public period and harmonic veto for preselected leads, both signs."""
from design import *
import zipfile
def label(data,k,period):
 record=data.get(str(k),{})
 alias=set(record.get('prior_modes',[])+record.get('ordinary_catalog',[]))
 near=[]
 for p in sorted(alias):
  for num,den in sorted({(n,1)for n in range(1,26)}|{(1,n)for n in range(1,26)}|{(n,j)for n in range(1,5)for j in range(1,5)if math.gcd(n,j)==1}):
   error=abs(period*den/p/num-1.)
   if error<=.003:
    near.append(f'{num}/{den} x {p:.7f} d')
 return near
def run(root):
 gross=[]
 catalog=read(D/'public_periods.json')
 for row in rows(root/'evidence_stress.csv'):
  p=float(row['P']);k=row['KIC'];near=label(catalog,k,p)
  gross.append(dict(key=row['key'],KIC=k,sign=row['sign'],P=p,gate=row['gate'],explicit_prior=bool(near),earlier=' | '.join(near),requires_ttv_review=(k in ('10925104','7870390','10318874','8845205'))))
 if gross:save(root/'external.csv',gross)
 else:(root/'external.csv').write_text('key,KIC,sign,P,gate,explicit_prior,earlier,requires_ttv_review\n')
 print('Prior checks',len(gross),'alias flags',sum(v['explicit_prior']for v in gross),'otherwise passing',sum(v['gate']=='True'and not v['explicit_prior']for v in gross))
if __name__=='__main__':
 import sys
 run(Path(sys.argv[1])if len(sys.argv)>1 else D)
