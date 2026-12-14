"""One immutable C16 test for the EPIC 211716629 clock selected in C5 and C18."""
from forecast_211716629 import *
from check_products import address
from register_c16_pair import inputs as earlier_inputs

def inputs():
 f=set(earlier_inputs())
 f.update([D/'inputs.csv',D/'inputs.json',D/'stellar_context.json'])
 f.update(D/'everest'/n for n in ('sample.csv','split.json'))
 f.update((D/'everest2').glob('*.csv'));f.add(D/'everest2/split.json')
 f.update((Path('findings/everest2')).rglob('*.csv'))
 f.update(TEST/k for k in ('protocol.md','draws.csv','forecast.json','injections.csv'))
 f.update(Path(n+'.py')for n in ('everest_fetch everest_plan rescued_scan reset_guard rescued_compare continuation_plan continuation_fetch continuation_search repeat_diagnostics forecast_211716629 register_211716629 verify_211716629').split())
 return sorted(f)
def records():
 root=A/'records'/str(E);meta={}
 for key in ('k2.raw','ps.raw','toi.raw','fop.raw','fop_page.raw'):
  q=json.loads((root/(key+'.json')).read_bytes())
  if sha((root/key).read_bytes())!=q['sha256']:raise ValueError(key)
  meta[key]=q
 a=json.loads((root/'fop.raw').read_bytes())
 assert not a.get('planet_parameters')and not a['basic_info'].get('confirmed_planets')
 assert str(a['basic_info']['tic_id'])=='21247885'
 for k in ('ps.raw','toi.raw','k2.raw'):assert not list(csv.DictReader((root/k).open()))
 return dict(aliases=a['basic_info']['star_names'],sources=meta,files=[{k:b.get(k)for k in ['fid','ftag','fname','fdesc','ftype']}for b in a['files']])
def register():
 if REG.exists()or SEAL.exists():raise RuntimeError('cannot overwrite existing registration')
 assert sample()[E].train==(5,18)and sample()[E].test==(16,)
 for folder in ['test','train','pdc','everest_light','everest_prefix','everest2','latek','nearby','phase','blocked','external']:
  assert not any((A/folder).glob(f'{E}*16.*')),folder
 assert not any((A/'checks'/str(E)).glob('*_16.*'))
 assert not any(str(E)in(q['first_epic'],q['second_epic'])for q in csv.DictReader(open('findings/pairs.csv')))
 assert not any(str(E)==q['epic']for q in csv.DictReader(open('findings/identifier_hits.csv')))
 f=json.loads((TEST/'forecast.json').read_bytes())
 doc=dict(epic=E,tic=21247885,train=[5,18],test=16,cycles=CYCLES,split=LOCK,selection=SPLIT,
   predictions=f['predictions'],probabilities=f['probabilities'],catalogs=records(),previous_controls=control_replay(),
   inputs={str(p):sha(p.read_bytes())for p in inputs()},primary=address(E,16,'ever'),pdc=address(E,16,'mast'),sff='https://archive.stsci.edu/hlsps/'+product(E,16))
 write(REG,pack(doc));write(SEAL,pack(dict(epic=E,campaign=16,utc=stamp(),registration_sha256=sha(REG.read_bytes()))))
 print('seal',sha(SEAL.read_bytes()),'registration',sha(REG.read_bytes()),'inputs',len(doc['inputs']),flush=True)
def authorized(digest):
 if len(digest)!=64 or digest!=sha(SEAL.read_bytes()):raise RuntimeError('invalid seal')
 s=json.loads(SEAL.read_bytes())
 if sha(REG.read_bytes())!=s['registration_sha256']:raise RuntimeError('changed registration')
 q=json.loads(REG.read_bytes())
 if s['epic']!=E or q['epic']!=E or q['train']!=[5,18]or q['test']!=16 or q['split']!=LOCK or q['selection']!=SPLIT:raise RuntimeError('wrong registration')
 if sample()[E].train!=(5,18) or sample()[E].test!=(16,):raise RuntimeError('wrong assignment')
 for p,h in q['inputs'].items():
  if sha(Path(p).read_bytes())!=h:raise RuntimeError('changed input '+p)
 return q
if __name__=='__main__':register()
