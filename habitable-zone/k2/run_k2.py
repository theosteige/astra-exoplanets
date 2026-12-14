"""Replay the K2 search, with explicit access modes and no science holdout requests."""
from pathlib import Path
import os,subprocess,sys,csv,json,hashlib
for name in 'OPENBLAS_NUM_THREADS OMP_NUM_THREADS MKL_NUM_THREADS BLIS_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS'.split():os.environ[name]='1'
os.chdir(Path(__file__).resolve().parent)
Path('tmp').mkdir(exist_ok=True)

def call(*args):
 print('Running',*args,flush=True)
 subprocess.run([sys.executable,'-u',*map(str,args)],check=True)
def offline():
 from acquire import sample,sha,D
 from acquire_ext import ext_sample
 from input_manifest import omitted,folder
 from pdc import pdc_sample
 from verify_controls import controls
 from checks_summary import summarize
 from audit_pairs import audit
 from calibrate import selection
 print('K2 primary EPIC',len(sample()),'PDC subset',len(pdc_sample()))
 for stage in ['primary','external','blocked']:
  if stage!='primary':print('K2',stage,len(ext_sample(stage)))
  p=folder(stage)/'inputs.csv'
  if p.exists():
   assert sha(p.read_bytes())==json.loads(p.with_suffix('.json').read_text())['ledger_sha256']
   print(stage,'excluded observations',len(omitted(stage)))
 for name,digest in json.loads((D/'stellar_context.json').read_text())['files'].items():
  assert sha((D/name).read_bytes())==digest
 for name in ['findings/identifier_hits.csv','design/injections.csv']:
  p=Path(name);assert sha(p.read_bytes())==json.loads(p.with_suffix('.json').read_text())['sha256']
 assert summarize()==Path('findings/multi_checks/decisions.json').read_bytes()
 assert selection()==Path('design/injections.csv').read_bytes()
 controls();audit();print('K2 offline verification passed')
def maps():
 import ensemble
 from acquire import sha,D
 data=json.loads((D/'ensemble.json').read_text())
 for c,x in data.items():
  dst=ensemble.MAP/f'c{c}.csv'
  if not dst.exists()or sha(dst.read_bytes())!=x['table_sha256']:ensemble.build(int(c))
  assert sha(dst.read_bytes())==x['table_sha256'],f'K2 campaign {c} comparison mismatch'
 print('All campaign comparison maps agree')
def primary():
 call('acquire.py',0,5156,2);call('input_manifest.py','primary','verify')
 maps();call('search.py',0,5156);call('primary_review.py','primary')
 call('clean_search.py',0,5156);call('primary_review.py','clean')
 call('calibrate.py','primary')
def pdc():
 call('pdc.py','fetch',0,702,1);call('pdc.py','verify')
 call('scan_pdc.py','maps');call('scan_pdc.py','scan');call('scan_pdc.py','compare');call('control_summary.py','pdc')
def stage_scan(stage,hi,vets):
 call('search_ext.py',stage,'maps')
 call('search_ext.py',stage,'scan',0,hi,1)
 call('control_summary.py',stage)
 call('search_ext.py',stage,'scan',0,hi)
 call('search_ext.py',stage,'rank')
 call('search_ext.py',stage,'vet',vets)
 call('control_summary.py',f'tmp/{stage}/vet.csv')
 call('calibrate.py',stage)
def extension(stage,retrieve=True):
 hi,vets=(1553,240)if stage=='external'else(8000,460)
 if retrieve:
  call('acquire_ext.py',stage,0,hi,2);call('acquire_ext.py','recover',stage)
  call('input_manifest.py',stage,'verify')
 stage_scan(stage,hi,vets)
def additional(stage):
 if stage=='everest':
  call('everest_plan.py');call('everest_fetch.py','fetch');call('everest_receipt.py')
 elif stage=='latek':
  call('latek_fetch.py','fetch');call('latek_fetch.py','audit')
 else:raise ValueError(stage)
 call('rescued_scan.py','run',stage);call('rescued_scan.py','rank',stage,'--save')
 call('reset_guard.py',stage,'--save')
 if stage=='everest':call('rescued_compare.py')
def outcomes():
 # Re-evaluate the archived decisions and forecast hashes without requesting any exposures.
 call('verify_science.py')
 call('verify_c16_pair.py','14c467d8001b5885b7697f8b354041468340b0c1b5d2c21b5c43df6828d83ec4')
 call('verify_212609826.py','1e71378aa1f63ccd794ec1d096d00b87310f88e6826944ef071130af67008ff4')
 call('verify_211904757.py','fb5204924d62f12499d58f4634986683e71d96c9afb20b1c154f6d23b0842b49')
 for p,d in [
   ('c16_pair/result.json','0cf08b26d8c61bb23f344978938d9688a66ed6c97eae0a875066af0ccdde4610'),
   ('secondary/212609826/c17/result.json','82b26d45c35a7e1beca92434993d0a6e7ec7d63b41b1948e5da86b39b1bb1d4f'),
   ('secondary/211904757/c16/result.json','66b1fcb535ca49f0496c6d8a85b33df37e753ea2301bddd98c08cbb3b03148da')]:
  if hashlib.sha256((Path('findings')/p).read_bytes()).hexdigest()!=d:raise ValueError(p+' changed')
 print('All five prospective science records verified')
def main(args):
 for action in args or ['check']:
  if action=='check':offline()
  elif action=='controls':call('verify_controls.py','--retrieve','--refit')
  elif action=='checks':call('record_checks.py','verify')
  elif action=='maps':maps()
  elif action=='primary':primary()
  elif action=='pdc':pdc()
  elif action in ('external','blocked'):extension(action)
  elif action in ('everest','latek'):additional(action)
  elif action=='outcomes':outcomes()
  elif action=='all':main(['check','outcomes','controls','primary','checks','pdc','external','blocked','everest','latek'])
  else:raise ValueError(action)
if __name__=='__main__':main(sys.argv[1:])
