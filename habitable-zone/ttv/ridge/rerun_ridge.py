"""Inner receipt, prediction and numeric replay. Invoked only from the unpacked release."""
from freeze_test import *
import shutil,subprocess,io
def verify_archive():
 h=verify_test();r=read(T/'release.json')
 assert r['sha256']==h and r['remote']=='a8d5e558e05348db82505c8e105b1b2639bcd63b'
 assert read(T/'lock.json')['utc']<r['utc']
 ledger=decoded(T/'ledger.json.gz');stars,roles=check()
 accepted=0;failed=0;missing=[];n=defaultdict(list)
 for x in roles:
  if x['role']=='discovery':n[x['source_id']].append(x)
 for row,star in zip(ledger,stars):
  g=star['source_id'];assert row['key']==g
  p=D/'discovery'/(g+'.json');meta=read(p)
  assert digest(p)==row['receipt']and meta['star']==star and meta['release']==read(D/'release.json')
  assert digest(D/'searches'/(g+'.json.gz'))==row['search']and digest(D/'local'/(g+'.json.gz'))==row['camera']
  assert [v['role']for v in meta['attempts']]==n[g]
  for one in meta['attempts']:
   assert one['role']['role']=='discovery'and 1<=int(one['role']['sec'])<=55
   for req in one['requests']:assert req['utc']>meta['release']['utc']
   if one['role']['sec']in meta['accepted']:
    a=one['requests'][-1];assert a['status']==200 and len(a['sha256'])==len(a['array_sha256'])==64
    accepted+=1
   else:failed+=1
 assert (accepted,failed)==(1887,4)
 groups=read(T/'lock.json')['stars'];verified=0;attempted=0
 results=read(D/'reserve/outcomes.json')
 assert len(results)==len(groups)==5
 for u,out in zip(groups,results):
  x=u['star']['tic'];assert out['tic']==x
  assert [p['index']for p in out['results']]==[p['index']for p in u['families']]
  missed=[]
  for v in u['visits']:
   j=D/'reserve'/x/(v['sec']+'.json');q=read(j);attempted+=1
   assert q['auth']==r and q['visit']==v and v['role']=='reserve'
   assert all(a['url']==v['url']and a['request']>r['utc']for a in q['attempts'])
   if q['success']:
    assert digest(j.with_suffix('.npz'))==q['meta']['reduced_sha256']
    verified+=1
   else:assert not j.with_suffix('.npz').exists();missed.append(int(v['sec']))
  assert out['nvalid']==len(u['visits'])-len(missed)and out['missing']==missed
 assert attempted==69
 from tally import record_all
 record_all()
 print('Discovery receipts',accepted,'accepted,',failed,'absent. New TESS measurements',verified,'accepted of',attempted,flush=True)
 print('Seal',h,'remote',r['remote'],flush=True)
def restore(st,cache,public):
 from collect import validate,urls,pull
 import numpy as np
 g=st['source_id'];p=D/'discovery'/(g+'.npz');cat=read(p.with_suffix('.json'));src=cache/p.name
 if public and not src.exists():
  units={}
  for req in cat['attempts']:
   visit=req['role'];s=visit['sec']
   if s not in cat['accepted']:continue
   hist=[];arr=pull(st,visit,hist);assert arr is not None
   a=req['requests'][-1];b=hist[-1]
   assert b['url']in urls(st,visit)
   for k in ('sha256','bytes','n','array_sha256'):assert a[k]==b[k],(g,s,k)
   units[s]=arr
  pack=io.BytesIO();np.savez_compressed(pack,**units);buf=pack.getvalue();assert sha(buf)==cat['npz']
  with src.open('xb')as f:f.write(buf)
 assert src.exists()and digest(src)==cat['npz']
 if p.exists():assert digest(p)==cat['npz']
 else:
  try:os.link(src,p)
  except OSError:shutil.copyfile(src,p)
 validate(st,D/'discovery')
def call(script,*args):
 print('Running',script,*args,flush=True)
 r=subprocess.run([sys.executable,'-B',script,*map(str,args)],cwd=D,stdout=subprocess.PIPE)
 if r.returncode:print(r.stdout.decode()[-900:]);r.check_returncode()
def rerun(mode,cache=None):
 verify_archive()
 if mode=='integrity':return
 from run import calculate,savegz,permitted
 from robust import evaluate_all
 from retrospective import old
 selected=set(CASES)|{26};stars=permitted()[1]
 if mode=='compact':
  todo=[st for st in stars if int(st['rank'])in selected]
 else:
  if mode=='public':cache.mkdir(parents=True,exist_ok=True)
  assert cache.is_dir();todo=stars
 for st in todo:
  if mode!='compact':restore(st,cache,mode=='public')
  p=D/'searches'/(st['source_id']+'.json.gz');assert p.exists()
  savegz(p,calculate(st,D/'discovery',True))
  if int(st['rank'])%20==0:print('Verified through discovery rank',st['rank'],flush=True)
 print('Exact signed discovery reruns',len(todo),flush=True)
 if mode!='compact':
  call('calibrate.py');call('injections.py','--compare');call('samecadence.py')
  call('robust.py');call('conditional.py')
 else:
  reduced=evaluate_all(selected)
  assert reduced==[x for x in decoded(D/'robust.json.gz')if x['rank']in selected]
 call('inspect_ranks.py','--freeze');call('climates.py');call('blends.py')
 call('joint_clock.py');call('retrospective.py')
 call('take_test.py','--verify-archive'if mode=='public'else'--offline')
 for row in read(D/'reserve/outcomes.json'):print('TIC',row['tic'],'visits',row['nvalid'],'passed',row['pass_indices'])
 print('Complete',mode,'numerical comparison',flush=True)
if __name__=='__main__':
 assert __debug__
 rerun(sys.argv[1],Path(sys.argv[2])if len(sys.argv)>2 else None)
