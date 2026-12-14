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
   if error<=.003 or k in [7603200,'7603200']and num==den==1 and error<=.035:
    near.append(f'{num}/{den} x {p:.7f} d')
 return near
def audit():
 known=read(D/'public_periods.json');live=read(D/'local.json')
 exo=D.parent.parent/'ffi/repository/exo_records.zip'
 assert digest(exo)==live['sources']['exo_records.zip']['sha256']
 out={}
 with zipfile.ZipFile(exo)as z:
  for n in z.namelist():
   if not '123357864-tce-541136'in n or not n.endswith('.json'):continue
   b=z.read(n);v=json.loads(b)
   out[n]=dict(sha256=sha(b),fields={a:v[a]for a in ['tic','period_days','duration_hours','verdict','reason']if a in v})
 vals=[x['fields']for x in out.values()]
 assert len(vals)==2 and any(v.get('period_days')==541.136 and v['tic']==123357864 for v in vals)
 assert any(v.get('verdict')=='false-positive'for v in vals)
 assert label(known,'10187017',541.136/3.)and label(known,7603200,94.3)and not label(known,'5185897',105.)
 (D/'exofinder.json').write_text(json.dumps(out,indent=1)+'\n')
def run(root):
 gross=[]
 catalog=read(D/'public_periods.json')
 for row in rows(root/'evidence_stress.csv'):
  p=float(row['P']);k=row['KIC'];near=label(catalog,k,p)
  gross.append(dict(key=row['key'],KIC=k,sign=row['sign'],P=p,gate=row['gate'],explicit_prior=bool(near),earlier=' | '.join(near),requires_ttv_review=(k in ('7603200','7700622'))))
 if gross:save(root/'external.csv',gross)
 else:(root/'external.csv').write_text('key,KIC,sign,P,gate,explicit_prior,earlier,requires_ttv_review\n')
 print('Prior checks',len(gross),'alias flags',sum(v['explicit_prior']for v in gross),'otherwise passing',sum(v['gate']=='True'and not v['explicit_prior']for v in gross))
if __name__=='__main__':
 import sys
 if sys.argv[1:]==['catalog']:audit()
 else:run(Path(sys.argv[1])if len(sys.argv)>1 else D)
