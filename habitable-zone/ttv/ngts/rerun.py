"""Internal checks on a disposable copy created by replay.py."""
from freeze import *
import lock8,verify_correction as vc,audit_totals,shutil,time
def check(x,path):
 k=load(D/path)
 assert json.loads(json.dumps(x,allow_nan=False))==k,path
def restore(st,key,folder,cache):
 import retrieve,correct
 new=cache/folder;new.mkdir(parents=True,exist_ok=True)
 (new/'issues').mkdir(exist_ok=True)
 src=new/f'{key}.json'
 old=load(D/folder/src.name)
 if folder=='reduced':ok=retrieve.one(st,new,old['mode'])
 else:ok=correct.one(st,new)
 assert ok,(key,folder)
 rec=load(src)
 for col in ['input_sha256','array_sha256','product','rows','star','key','reduced']:
  assert rec[col]==old[col],(key,col,'archive or numerical change')
 if folder=='corrected':assert old['gate']==rec['gate']
def main():
 t0=time.monotonic()
 assert __debug__
 role=sys.argv[1];assert role in ('compact','cache','integrity','redownload','spot')
 cache=Path(sys.argv[2])if len(sys.argv)==3 else None
 entire=role in ('cache','redownload')
 assert verify()==lock8.A and vc.audit()==lock8.C
 assert lock8.verify_lock()=='81f4b7eae68be054e85d899a98dfb8ecd071e38d7c177df296f9612f6203dffc'
 check(audit_totals.totals(),'totals.json')
 src=load(D/'test8/result.json')
 assert src['sha']==digest(D/'test8/visits.npz')and len(src['info'])==5
 scope=load(D/'forecast8/lock.json')
 for v,info in zip(scope['visits'],src['info']):
  rec=load(D/'test8/native'/(v['sec']+'.json'))
  assert rec['release']==src['release']==load(D/'forecast8/release.json') and rec['visit']==v
  assert int(v['sec'])==info['sec'] and rec['meta']['measurement_sha256']==info['raw']
  assert all(u['utc']>rec['release']['utc']and u['url']==v['url']for u in rec['attempts'])
 print('All registrations, ground totals and sector identities verified.',flush=True)
 if role=='integrity':return
 import numpy as np
 import eligible,correct,detect,dealias,inject,consensus,edgecases,ground_clock,sim8,ctrl8,validation8,test8
 correct.AUTH=eligible.access();paths=eligible.source_sets(D)
 picks=[]
 for st in eligible.table_rows().values():
  which=eligible.availability(st,paths)
  assert which!='pending'
  if which not in ('primary','alternate'):continue
  if not entire and st['role']!='control'and int(st['index'])not in (8,11):continue
  key=st['key'];folder='reduced'if which=='primary'else 'corrected'
  if role=='redownload'or(role=='spot'and int(st['index'])in (8,11)):restore(st,key,folder,cache)
  dest=D/folder/(key+'.npz')
  if entire:
   f=cache/folder/dest.name
   assert digest(f)==load(dest.with_suffix('.json'))['product'],str(f)
   if not dest.exists():shutil.copyfile(f,dest)
  eligible.read_approved(st,paths)
  picks.append((st,key,which))
 assert len(picks)==(182 if entire else 9)
 for j,(st,key,which)in enumerate(picks,1):
  if which=='primary':check(detect.result(st,paths.primary),f'primary/{key}.json')
  else:check(eligible.run(st,paths),f'redetect/{key}.json')
  check(dealias.one(st,paths),f'dealiased/{key}.json')
  if j%20==0 or j==len(picks):print('Reproduced both signed searches',j,'/',len(picks),flush=True)
 check(eligible.control_results(paths),'all_controls.json')
 if entire:
  data=consensus.build(paths);check(data,'consensus.json')
  assert consensus.ranking(data).to_csv(index=False,float_format='%.10g').encode()==(D/'ranking.csv').read_bytes()
  print('Consensus and ranking reproduced.',flush=True)
  cases=inject.trials(paths);assert len(cases)==40
  for j,(st,case)in enumerate(cases,1):
   check(inject.one(st,paths,case),'injections/'+st['index']+'_'+case+'.json')
   if j%10==0:print('Injection sets',j,flush=True)
 check(edgecases.run(paths),'edges.json')
 check(ground_clock.run(),'forecast8/posterior.json')
 check(sim8.simulate(),'forecast8/simulations.json')
 check(ctrl8.trial(),'forecast8/control.json')
 check(validation8.run(),'forecast8/quality.json')
 auth=test8.identity()
 assert auth==src['release']
 with np.load(D/'test8/visits.npz',allow_pickle=False)as f:lc={n:f[n]for n in f.files}
 if entire:
  native=cache/'test8/native'
  if role=='redownload':
   native.mkdir(exist_ok=True,parents=True)
   for visit in scope['visits']:
    rec=test8.pull(scope['star'],visit,auth,native)
    old=load(D/'test8/native'/(visit['sec']+'.json'))
    assert rec['meta']['measurement_sha256']==old['meta']['measurement_sha256']
  info,regenerated=test8.reduce(scope,auth,native)
  assert info==src['info']and set(lc)==set(regenerated)
  for n in lc:assert np.array_equal(lc[n],regenerated[n]),n
  print('Raw 9x9 pixels reproduced both aperture series in all five sectors.',flush=True)
 result=test8.summarize(lc)
 check(dict(sha=src['sha'],release=auth,info=src['info'],**result),'test8/result.json')
 assert not result['pass_all']
 print('Primary, p, mirror, aperture',result['primary']['score'],result['primary']['null_p'],result['mirror']['score'],result['aperture']['z'],flush=True)
 print('Exact',role,'replay succeeded in',round(time.monotonic()-t0,2),'s. Recurrence failed.',flush=True)
if __name__=='__main__':main()
