"""Look for aliases, coincident systematic epochs and strong clock-phase alternatives on D only."""
from evidence import *
from design import save,read
from collections import Counter
def aliases(data,k,P):
 items=data[str(k)];out=[]
 for family in ['ordinary_catalog','prior_modes']:
  for p in items[family]:
   for a,b in sorted({(i,j)for i in range(1,6)for j in range(1,6)if math.gcd(i,j)==1}|{(i,1)for i in range(1,41)}|{(1,i)for i in range(1,41)}):
    if abs(P*b/p/a-1.)<=.003:
     out.append(f'{family} {a}/{b} x {p:.8f}')
 return out
def assess(root):
 source=read(BASE/'public_periods.json');records=rows(root/'evidence_stress.csv')
 arr=allocation()[0]
 # Additional data in this comparison are exclusively the same signed D hashes.
 data={k:prepare(k,root/'derived')for k in arr};out=[];detail={}
 for v in records:
  k=int(v['KIC']);a=load(root/f'scan/{k}.json')[v['group']][int(v['idx'])]
  primary=observations(data[k],a);q=measure(primary);assert len(primary)==int(v['events'])
  per={z['n']:[]for z in primary}
  for j,l in data.items():
   if k==j:continue
   for h in observations(l,a):
    if h['n']not in per:continue
    s=h['signal'];t=h['sap']/h['se']
    per[h['n']].append(dict(peer=j,q=h['q'],z=s,sap=t))
  zmax=max([0]+[min(z['z'],z['sap'])for u in per.values()for z in u])
  repeated=max([0]+[sum(min(z['z'],z['sap'])>=2.50 for z in u)for u in per.values()])
  bad=[n for n,u in per.items()if any(min(z['z'],z['sap'])>=5.4 for z in u)or sum(min(z['z'],z['sap'])>=2.50 for z in u)>=2]
  reduced=measure([z for z in primary if z['n']not in bad])
  alias=aliases(source,k,a['P'])
  alert=bool(alias or bad)
  out.append(dict(key=v['key'],KIC=k,P=a['P'],sign=a['sign'],gate=v['gate'],aliases=' | '.join(alias),peer_max=zmax,peer_count=repeated,coincident=' '.join(map(str,bad)),retained=reduced.get('nominal',0.),requires_review=alert))
  detail[v['key']]=dict(comparisons=per,excluded=bad,retained=reduced,aliases=alias)
 if out:save(root/'scrutiny.csv',out)
 else:(root/'scrutiny.csv').write_text('key,KIC,P,sign,gate,aliases,peer_max,peer_count,coincident,retained,requires_review\n')
 (root/'scrutiny.json').write_text(json.dumps(detail,indent=1,allow_nan=False)+'\n')
 print('D evidence stress rows',len(out),'flags',sum(int(v['requires_review'])for v in out))
if __name__=='__main__':assess(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
