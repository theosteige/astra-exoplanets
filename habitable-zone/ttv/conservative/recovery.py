"""Signed, preselected calibration. No blind-test outcomes or new archival access."""
from checkpoint import *
from scan import match
def best(src,group):
 x=src[group];return x[0]['z']if x else 0.
def run(root):
 r=allocation()[0];design=load(BASE/'injection_plan.json');inputs=[];nulls=[];controls=[]
 for plan in design['plans']:
  k=int(plan['KIC']);meta=r[k]
  for sg,side,directory in [(1,'dip','positive'),(-1,'bright','negative')]:
   trial=load(root/directory/f'{k}.json')
   assert trial['allocation']==H and trial['truth']==plan and trial['injection_sign']==sg
   d=prepare(k,root/'derived',injection=(plan,sg))
   ev,j=safe(d,dict(plan,sign=sg))
   for mode in ['linear','smooth']:
    key=mode+'_'+side
    rank=match(plan,trial[key]);assert rank==trial['rank_'+key]
    z=predicted=phase=period=None;reasons=['miss'];stress_fail=[]
    if rank:
     q=trial[key][rank-1];w=evaluate(d,k,meta,q);t={**q,**w,'group':key}
     z=q['z'];predicted=w['predicted_z'];period=q['P'];reasons=rejected(t)
     a,b=centers(plan),centers(q);phase=float(np.median(np.min(abs(a[:,None]-b),axis=1))/plan['d'])
     if not reasons:
      _,_,_,_,metrics=scale(d,q)
      stress_fail=stress(t,metrics)
    inputs.append(dict(KIC=k,mode=mode,sign=sg,warp=plan['amplitude'],Rp=plan['Rp'],calendar=plan['predicted'],truth_z=j.get('nominal',0.),truth_safe=j.get('safe_z',0.),rank=rank,z=z,P=period,phase_error=phase,H_nominal=predicted,first=' '.join(reasons),stress=' '.join(stress_fail),gate=not(reasons or stress_fail)))
 for k,turn in design['swaps'].items():
  for folder in ('scan','swap'):
   z=load(root/folder/f'{k}.json')
   assert z['swap']==(turn if folder=='swap'else False)
   for g in ('linear_dip','linear_bright','smooth_dip','smooth_bright'):
    nulls.append(dict(KIC=k,run=folder,group=g,z=best(z,g),count=len(z[g])))
 for k,a in r.items():
  if not a['control']and not int(a['variability']):continue
  z=load(root/'scan'/f'{k}.json')
  controls.append(dict(KIC=k,control=a['control']or'activity only',**{g:dict(z=best(z,g),rank=z.get('rank_'+g),period=z[g][0]['P']if z[g]else None)for g in ('linear_dip','linear_bright','smooth_dip','smooth_bright')}))
 save(root/'recovery.csv',inputs);save(root/'nulls.csv',nulls)
 (root/'anchors.json').write_text(json.dumps(controls,indent=1,allow_nan=False)+'\n')
 for group in ('linear','smooth'):
  for sign in (1,-1):
   q=[v for v in inputs if v['mode']==group and v['sign']==sign]
   print(group,sign,len(q),sum(v['rank']is not None for v in q),sum(v['gate']for v in q))
 print('joint injections',sum(any(v['gate']for v in inputs if v['KIC']==p['KIC']and v['sign']==sg)for p in design['plans']for sg in (1,-1)))
 for z in controls:print(z['control'],z['linear_dip']['rank'],z['smooth_dip']['rank'])
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
