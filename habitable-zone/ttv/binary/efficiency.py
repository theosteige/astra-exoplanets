"""Apply the same signed, masked stress gates to recovered discovery-only injections. No new fitting."""
from checkpoint import *
from scan import match
from design import save
import collections
FIRST={'z':5.85,'nominal':6.,'safe_z':5.15,'sap_z':4.9,'loo':3.65,'loq':3.,'predicted_z':3.8,'neff':2.1,'quarters':3,'predicted_n':2,'predicted_q':2}
STRESS={'z':6.,'predicted_z':4.,'median_robust':5.75,'median_sap':5.25,'median_omit':3.9,'drop':4.50,'drop_sap':3.7,'min_z':4.75,'masked':4.55,'masked_sap':3.85,'masked_n':3}
def gate(x):
 def val(k):return float(x.get(k)or 0.)
 first=[k for k,minval in FIRST.items()if val(k)<minval]
 if val('predicted_n')==2 and (val('nominal')<7.8 or val('predicted_z')<3.75*math.sqrt(2.)):first.append('two_event')
 if val('events')<(5 if x['group'].startswith('offset')else 4):first.append('events')
 if val('Rp')>2.65:first.append('Rp')
 if not .35<=val('dur_ratio')<=1.36:first.append('duration')
 if abs(val('oddeven'))>3.35:first.append('oddeven')
 if val('max_share')>.68:first.append('max_share')
 second=[k for k,minval in STRESS.items()if val(k)<minval]
 return first,second
def check(root):
 q=rows(root/'evidence_stress.csv');d=json.loads(gzip.decompress((root/'evidence_detail.json.gz').read_bytes()))
 keep={x['key']for x in q}
 expected=set()
 for u in rows(root/'evidence.csv.gz'):
  key=u['KIC']+'_'+u['group']+'_'+u['idx']
  if not gate(u)[0]:expected.add(key)
 assert expected==keep
 out=[]
 for r in q:
  u=dict(r,masked_n=d[r['key']]['expanded_masks']['events']);first,second=gate(u)
  assert not first and (not second)==(r['gate']=='True')
  out.append(dict(key=r['key'],P=r['P'],Rp=r['Rp'],sign=r['sign'],gate=r['gate'],failed=' '.join(second)))
 if out:save(root/'rejected.csv',out)
 else:(root/'rejected.csv').write_text('key,P,Rp,sign,gate,failed\n')
 print('Exactly reproduced',len(q),'coarse cases and',len([u for u in out if u['gate']=='True']),'final passes')
def run(root):
 check(root)
 plans=load(BASE/'injection_plan.json')['plans'];R=allocation()[0];detail=[];out=[]
 for m in plans:
  k=int(m['KIC']);r=R[k];rad=m['Rp']
  for sign,side,label in [(1,'positive','dip'),(-1,'negative','bright')]:
   name=side+str(round(10.*rad))
   f=load(root/name/f'{k}.json');assert f['truth']==m and f['injection_sign']==sign
   fixed=dict(KIC=k,sign=sign,radius=rad,period=m['P'],variable=int(bool(m['k'])),duration_h=24.*m['d'])
   data=prepare(k,root/'derived',injection=(m,sign))
   expanded=prepare(k,root/'derived',injection=(m,sign),extra=[(p,e,w*2.)for p,e,w in mask(k)])
   seen=[]
   for family in ['linear','offset']:
    mode=family+'_'+label;idx=match(m,f[mode]);assert idx==f['rank_'+mode]
    if not idx:continue
    u=f[mode][idx-1];metrics=evaluate(data,k,r,u)
    _,_,_,_,stress=scale(data,u);wide=measure(observations(expanded,u))
    x=dict(metrics,**stress,z=u['z'],group=mode,masked=wide.get('nominal',0.),masked_sap=wide.get('sap_z',0.),masked_n=wide.get('events',0))
    quick,deep=gate(x)
    v=dict(**fixed,group=mode,index=idx,fitted=u['P'],nominal=x.get('nominal'),predicted=x.get('predicted_z'),robust=x['median_robust'],drop=x['drop'],drop_sap=x['drop_sap'],quick=' '.join(quick),stress=' '.join(deep))
    seen.append(v);detail.append(v)
   found=bool(seen);short=any(not x['quick']for x in seen);ok=any(not x['quick']and not x['stress']for x in seen)
   without=any(not x['quick']and set(x['stress'].split())<={'drop','drop_sap'} for x in seen)
   out.append(dict(**fixed,recovered=int(found),rank_one=int(any(x['index']==1 for x in seen)),short=int(short),passed=int(ok),without_drop=int(without)))
 save(root/'efficiency.csv',out);save(root/'efficiency_by_fit.csv',detail)
 print('radius sign total recovered rank1 shortlist passed if_drops_ignored')
 for radius in (1.3,1.6,2.3):
  for sign in (1,-1):
   part=[z for z in out if z['radius']==radius and z['sign']==sign];assert len(part)==6
   print(radius,sign,len(part),*(sum(x[key]for x in part)for key in ('recovered','rank_one','short','passed','without_drop')))
if __name__=='__main__':run(BASE)
