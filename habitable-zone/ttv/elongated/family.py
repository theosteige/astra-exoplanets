"""Complete prospective timing tests. Pure standard library, no retrieval functions."""
from freeze import D,load,save,read,digest,verify,SEAL,Counter
from pathlib import Path
import csv,datetime,math,json,sys,gzip
LOCK='36afe50019643b7c78312de09c531247f0471d167cc6810b6f93f9c1610f4ac9'
REMOTE='c2a6c9cf4ff269b55646a454ba47e5013d601816'
WHITELIST={8827931:([-1,-2],[11,15]),8745800:([3],[10,16]),1864065:([1],[3,6,10]),8172100:([1],[2,6]),9787456:([8,9],[8,9,10,16]),7370076:([-5,-7],[9,16]),10212662:([-1],[2,10]),3967326:([4,1004],[7,9,16,17]),9271644:([-1,-5,-6],[10,11,14,15]),8835876:([-4],[10,14]),8490993:([0],[5,7,15]),5128673:([0],[3,7,14]),7347246:([0],[5,6,13]),5860968:([0],[2,6,12]),3732035:([0],[6,7,10]),10055126:([0],[5,13])}
def phase_trials(obj):
 p=obj['prediction']['nominal'][0]
 return 65536 if p>230 else (32768 if p>130 else 16384)
def requested(root=D):
 allrows=read(root/'roles.csv.gz')
 return {k:[v for v in allrows if int(v['KIC'])==k and v['role']=='test'and int(v['quarter'])in qq]for k,(_,qq)in WHITELIST.items()}
def valid(pred,estimates):
 p,e,d,h=pred['mean']
 valid=sum(v[0]<=p<=v[1]and 109.076*v[3]*math.sqrt(h*1.e-6)<=2.5 and .32<=d*24/(1.815*v[3]*(p/v[4])**(1./3.))<=1.35 for v in estimates.values())
 return valid>=2 and pred['width_edge_probability']<.2
def reference(k,root):
 x=next(r for r in read(root/'controls.csv')if int(r['kepid'])==k)
 assert x['koi_disposition']=='CONFIRMED'
 p,e,d,h=map(float,[x['koi_period'],x['koi_time0bk'],x['koi_duration'],x['koi_depth']]);d/=24.
 return dict(nominal=[p,e,d],sample=[[p,e,d]],mean=[p,e,d,h],sd=[0.,0.,0.,.35*h],published=x)
def odd_only(original):
 # Additional cycles of P/2 occur halfway through each nominal period. Use a disjoint clock.
 def shift(r):
  p,e,d=r[:3];return [p,e+.5*p,d]+list(r[3:])
 return dict(nominal=shift(original['nominal']),sample=[shift(v)for v in original['sample']],mean=shift(original['mean']),sd=original['sd'],interleaved_period=original['nominal'][0]/2.)
def family(root=D):
 ledger=requested(root)
 hosts=load(root/'model.json')
 cases=[(int(r['KIC']),int(r['label']))for r in read(root/'challenge.csv')if r['gate']=='True']
 assert len(cases)==21
 approved={}
 for k,j in cases:
  z=load(root/f'clock/{k}_{j}/prediction.json')
  if valid(z['prediction'],hosts[str(k)]):approved[k,j]=z
 assert set(approved)=={(k,j)for k,(jj,qq)in WHITELIST.items()for j in jj if j not in (0,1004)}
 assert len(approved)==15 and sum(j>0 for k,j in approved)==6
 cal={int(v['q']):(float(v['start']),float(v['end']))for v in read(root/'calendar.csv')}
 result={}
 for k,(cases,qs)in WHITELIST.items():
  w=load(root/f'derived/{k}.json');assert w['allocation']==LOCK and w['release']==REMOTE
  assert [int(v['quarter'])for v in ledger[k]]==qs
  out=[];covered=set()
  for j in cases:
   if j:
    key=4 if j==1004 else j
    a=approved[k,key];sc=load(root/f'scan/{k}.json')
    assert a['KIC']==k and a['choice']==key and a['allocation']==LOCK
    assert a['trial']==sc['dip'if key>0 else'bright'][abs(key)-1]
    assert sc['arrays']==a['array_sha256']==w['array_sha256']and a['discovery_sources']=={str(x['q']):x['sha256']for x in w['sources']}
    assert all(x in a['test']for x in ledger[k])
    pred=a['prediction'];assert len(pred['sample'])==513
    use={x['q']for x in a['possible']}
    skip=False
    if j==1004:
     assert k==3967326 and use=={9,17}
     pred=odd_only(pred);label='interleaved shorter-period check';use={7,16}
    else:label='prospective dimming'if j>0 else'prospective brightening'
   else:
    pred=reference(k,root);use=set(qs)
    label='known positive';skip=pred['published']['kepler_name']
   assert len(use)>=2 and use<=set(qs);covered.update(use)
   p,e,d=pred['nominal'];windows=[]
   for q in sorted(use):
    a0,b0=cal[q]
    for n in range(math.ceil((a0-e-2.*d)/p),math.floor((b0-e+2.*d)/p)+1):
     vals=sorted(x[1]+x[0]*n for x in pred['sample'])
     if j in (4,1004)and k==3967326:
      mid=(approved[k,4]['prediction']['nominal'][1]-e-p*n+.5*p)%p-.5*p
      if j==1004:assert abs(mid)>.48*p
      else:assert abs(mid)<.001
     windows.append(dict(q=q,n=n,nominal=e+p*n,lo=vals[int(.025*len(vals))],hi=vals[int(.975*len(vals))]))
   assert set(t['q']for t in windows)==use
   z=dict(KIC=k,choice=j,allocation=LOCK,eligible=j not in (0,1004),sign=1 if j>=0 else -1,
          skip=skip,label=label,minimum=dict(n=2,q=2),test=ledger[k],use=sorted(use),windows=windows,prediction=pred)
   z['phase_grid']=phase_trials(z);out.append(z)
  assert covered==set(qs)
  result[str(k)]=out
 return result
if __name__=='__main__':
 a=family()
 print('families',len(a),'quarters',sum(len(g[0]['test'])for g in a.values()),'signals',Counter(t['label']for g in a.values()for t in g))
 for k,v in a.items():
  for t in v:print(k,t['choice'],t['use'],[round(r['nominal'],3)for r in t['windows']])
