"""An explicit union of acceptable primary and alternate associations for analysis."""
import correct,controls
from detect import *
from types import SimpleNamespace
def access():
 return correct.current()
def source_sets(base):
 return SimpleNamespace(root=base,primary=base/'reduced',corrected=base/'corrected',cross={v['key']:v for v in load(D/'association/crosswalk.json')},active=correct.records())
def read_approved(st,paths):
 key=st['key'];v=paths.cross[key]
 if v['aligned']:
  assert v['bit_pass']and v['num_pass']and key not in paths.active
  src=paths.primary;meta=verify_unit(st,src)
 else:
  assert not v['bit_pass']and key in paths.active and not (paths.corrected/'issues'/(key+'.json')).exists()
  src=paths.corrected;meta=correct.check_product(st,src,load(D/'authorization.json'))
 with np.load(src/(key+'.npz'),allow_pickle=False)as ff:t,f,s=[ff[a].astype('d')for a in 'tfs']
 assert np.all(s>0)and np.all(np.isfinite(s))and np.all(np.isfinite(f))
 return meta,t,f,s
def availability(st,paths):
 key=st['key'];v=paths.cross[key]
 if v['aligned']:return 'primary'
 if key not in paths.active:return 'excluded'
 if (paths.corrected/'issues'/(key+'.json')).exists():return 'rejected'
 if (paths.corrected/(key+'.json')).exists():return 'alternate'
 return 'pending'
def run(st,base):
 item=availability(st,base)
 assert item=='alternate'
 meta,t,f,s=read_approved(st,base)
 return dict(key=st['key'],index=int(st['index']),tic=st['tic'],star=meta['input_sha256'],array=meta['array_sha256'],**detect(st,t,f,s))
def control_results(base):
 out=[];regular=controls.read
 try:
  controls.read=read_approved
  for p in table(D/'published.csv'):
   st=table_rows()[p['SOURCE_ID']];status=availability(st,base)
   if status not in ('primary','alternate'):continue
   path=(D/'primary'if status=='primary'else D/'redetect')
   r=controls.known(st,p,base,path);r['source']=status;out.append(r)
   print(p['pl_name'],status,r['forced']['n'],round(r['forced']['z']or 0,2),[(x['sign'],x['rank'])for x in r['blind_matches']][:4],flush=True)
 finally:controls.read=regular
 return out
def main():
 a=argparse.ArgumentParser();a.add_argument('--controls',action='store_true');a.add_argument('--base',type=Path,default=D);a.add_argument('--compare',action='store_true')
 arg=a.parse_args();paths=source_sets(arg.base);access();targ=D/'redetect';targ.mkdir(exist_ok=True)
 for st in table_rows().values():
  if arg.controls and st['role']!='control':continue
  tag=availability(st,paths)
  if tag!='alternate':continue
  q=targ/(st['key']+'.json')
  if q.exists()and not arg.compare:continue
  j=run(st,paths)
  if arg.compare:assert j==load(q)
  else:record(q,j)
  print(tag,st['index'],st['host']or st['key'],[(k,round(j[k][0]['rank'],3),round(j[k][0]['P'],5),round(j[k][0]['Rp'],3))for k in ('dip','bright')if j[k]],flush=True)
 if arg.controls:
  r=control_results(paths);q=D/'all_controls.json'
  if q.exists():assert load(q)==r
  else:record(q,r)
if __name__=='__main__':main()
