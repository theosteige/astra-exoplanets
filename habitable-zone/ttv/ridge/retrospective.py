"""Named, historical TGLC positive and inverted controls for the temporal test."""
from prospective import *
from calibrate import curves
def old():
 verify()
 p=json.loads(gzip.decompress((D/'posterior.json.gz').read_bytes()))
 r=next(q for q in p if q['rank']==2 and q['sign']==1)
 base=trial_models(r);fact=base/base[:1];relative=base[:,1]-base[0,1]
 rows=[]
 for co in read(D/'controls/index.json'):
  cs=curves(co['star'],D/'controls',co)
  used=[c for c in cs if c.sec>=27]if len([c for c in cs if c.sec>=27])>=3 else cs
  if len(used)<3:continue
  a=co['hours']/r['dur'];p=co['P'];e=co['E']
  model=np.column_stack([p*(1.+a*(fact[:,0]-1.)),e+relative*a,base[:,2]*a,base[:,3]])
  model[0,3]=.13
  primary={};secondary={}
  for kind,dest in [('combo',primary),('ap',secondary)]:
   for c in curves(co['star'],D/'controls',co,kind=kind):
    if c.sec in [v.sec for v in used]:dest[c.sec]=(c.time,c.y*1.e6,c.dt,c.sig*1.e6)
  seed=int(co['tic'])
  a=measure(primary,secondary,model,1,seed);b=measure(primary,secondary,model,-1,seed)
  reverse=lambda f:{j:(t,-y,dt,sig)for j,(t,y,dt,sig)in f.items()}
  inv=measure(reverse(primary),reverse(secondary),model,-1,seed)
  assert inv==a
  rows.append(dict(name=co['name'],tic=co['tic'],sectors=list(primary),known=a,bright=b,exact_inverse=True))
  print(co['name'],len(primary),a['pass_gate'],a['main'].get('score'),a['main'].get('one_tail'),b['pass_gate'],b['main'].get('score'),flush=True)
 assert sum(x['known']['pass_gate']for x in rows)>=2 and not any(x['bright']['pass_gate']for x in rows)
 return rows
if __name__=='__main__':
 p=T/'retrospective.json';out=old()
 if p.exists():assert read(p)==out
 else:write(p,out)
