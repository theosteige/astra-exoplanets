"""Create before retrieval. Never rewrite a seal or registration."""
from c16_pair import *
from c16_score import control_replay,synthetic
SEAL=OUT/'seal.json'
REG=OUT/'registration.json'
def pack(x):return (json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+'\n').encode()
def inputs():
 files=[Path('design')/s for s in ['sample.csv','history.csv','split.json','pdc.json','pdc_inputs.csv','stellar.csv']]
 files+=[Path('findings')/s for s in ['positive.csv','identifier_hits.csv','pairs.csv']]
 files+=[OUT/'protocol.md',OUT/'integer_aliases.csv']+[OUT/f'{e}_draws.csv'for e in PAIRS]
 for d in ['controls','pdc_triage','c5_resilience']:files+=sorted(p for p in Path('findings',d).iterdir()if p.is_file())
 files+=list(map(Path,['sequence_k2.cpp','control_protocol.md','requirements_212609826.txt']))
 scripts='acquire search prep joint seal check_products compare shortlist rank_k2 clean_search ensemble depth_stress heldout pdc pdc_plan scan_pdc pdc_triage pdc_everest everest_prefix verify_controls c5_resilience c5_sensitivity c16_pair c16_score register_c16_pair verify_c16_pair'
 files+=[Path(p+'.py')for p in scripts.split()]
 return sorted(files)
def evidence(e):
 fop=json.loads((A/f'records/{e}/fop.raw').read_bytes())
 assert not fop.get('planet_parameters') and not fop['basic_info'].get('confirmed_planets')
 assert not any(int(q['epic'])==e for q in csv.DictReader(open('findings/identifier_hits.csv')))
 assert not any(str(e)in (x['first_epic'],x['second_epic'])for x in csv.DictReader(open('findings/pairs.csv')))
 prior=json.loads((A/f'records/{e}/summary.json').read_bytes())
 assert not any(prior[k]['rows']for k in ('ps','k2','toi'))
 meta={}
 for p in sorted((A/f'records/{e}').glob('*.json')):
  if p.name=='summary.json':continue
  item=json.loads(p.read_bytes())
  if 'sha256'not in item:continue
  assert sha(p.with_suffix('').read_bytes())==item['sha256']
  meta[p.with_suffix('').name]={k:item[k]for k in ('sha256','url','size','time')}
 return dict(sources=meta,aliases=fop['basic_info']['star_names'],files=[{k:q.get(k)for k in ('ftag','fid','fname','ftype','fdesc')}for q in fop['files']])
def register():
 if SEAL.exists()or REG.exists():raise RuntimeError('seal or registration exists')
 for e in PAIRS:
  for path in [paths(e,16,'test')[0],A/f'test/{e}_pdc16.fits',A/f'pdc/{e}_c16.npz',A/f'checks/{e}/mast_16.fits',A/f'everest_prefix/{e}_c16.fits.gz']:
   if path.exists():raise RuntimeError('prior access '+str(path))
 q=dict(split=LOCK,training=[5,18],test=16,forecasts=forecast(),control_replay=control_replay(),synthetic=synthetic(),
   evidence={str(e):evidence(e)for e in PAIRS},inputs={str(p):sha(p.read_bytes())for p in inputs()})
 write(REG,pack(q));write(SEAL,pack(dict(utc=stamp(),registration_sha256=sha(REG.read_bytes()),epics=list(PAIRS),test=16)))
 print('seal',sha(SEAL.read_bytes()),'registration',sha(REG.read_bytes()),flush=True)
def authorized(digest):
 if len(digest)!=64 or sha(SEAL.read_bytes())!=digest:raise RuntimeError('invalid digest')
 s=json.loads(SEAL.read_bytes())
 if sha(REG.read_bytes())!=s['registration_sha256']:raise RuntimeError('modified registration')
 q=json.loads(REG.read_bytes())
 if q['split']!=LOCK or list(PAIRS)!=s['epics']or q['test']!=16 or q['training']!=[5,18]:raise RuntimeError('invalid assignment')
 for e in PAIRS:
  if sample()[e].train!=(5,18)or sample()[e].test!=(16,):raise RuntimeError('modified split')
 for p,v in q['inputs'].items():
  if sha(Path(p).read_bytes())!=v:raise RuntimeError('changed input '+p)
 return q
if __name__=='__main__':register()
