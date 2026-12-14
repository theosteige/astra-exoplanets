"""One trial and one reserved campaign. Acquire no test data while registering."""
from c16_211904757 import *
from check_products import address
from everest_fetch import SPLIT
from register_c16_pair import inputs as earlier_inputs,pack
SEAL=TEST/'seal.json';REG=TEST/'registration.json'
def inputs():
 files=set(earlier_inputs())
 files.update(Path('design/everest')/n for n in ['sample.csv','split.json'])
 files.update(Path(n+'.py')for n in 'everest_fetch everest_plan rescued_scan reset_guard discovery_211904757 c16_211904757 register_211904757 verify_211904757'.split())
 files.update([ROOT/'discovery.json',TEST/'injections.csv',TEST/'protocol.md'])
 files.update(ROOT.glob('*.csv'))
 return sorted(files)
def records():
 f=A/'records'/str(E);meta={}
 for key in ('k2.raw','ps.raw','toi.raw','fop.raw','fop_page.raw'):
  q=json.loads((f/(key+'.json')).read_bytes());assert sha((f/key).read_bytes())==q['sha256']
  meta[key]=q
 a=json.loads((f/'fop.raw').read_bytes());assert not a.get('planet_parameters')and not a['basic_info'].get('confirmed_planets')
 for k in ('ps.raw','toi.raw','k2.raw'):assert not list(csv.DictReader((f/k).open()))
 return dict(aliases=a['basic_info']['star_names'],sources=meta,files=[{k:b.get(k)for k in ['fid','ftag','fname','fdesc','ftype']}for b in a['files']])
def register():
 if SEAL.exists()or REG.exists():raise RuntimeError('cannot overwrite a seal')
 assert sample()[E].train==(5,18)and sample()[E].test==(16,)
 for folder in ['test','train','pdc','everest_light','everest_prefix']:
  assert not any((A/folder).glob(f'{E}*16.*')),folder
 assert not any((A/'checks'/str(E)).glob('*_16.*'))
 assert not any(str(E)in(q['first_epic'],q['second_epic'])for q in csv.DictReader(open('findings/pairs.csv')))
 assert not any(str(E)==q['epic']for q in csv.DictReader(open('findings/identifier_hits.csv')))
 forecast=json.loads((ROOT/'discovery.json').read_bytes())['forecast']
 c=control_replay()
 doc=dict(epic=E,train=[5,18],test=16,cycles=CYCLES,split=LOCK,selection=SPLIT,predictions=forecast['predictions'],
    probability=forecast['probability'],catalogs=records(),previous_controls=c,
    inputs={str(p):sha(p.read_bytes())for p in inputs()},primary=address(E,16,'ever'),pdc=address(E,16,'mast'),sff='https://archive.stsci.edu/hlsps/'+product(E,16))
 write(REG,pack(doc))
 write(SEAL,pack(dict(epic=E,campaign=16,utc=stamp(),registration_sha256=sha(REG.read_bytes()))))
 print('seal',sha(SEAL.read_bytes()),'registration',sha(REG.read_bytes()),flush=True)
def authorized(digest):
 if len(digest)!=64 or digest!=sha(SEAL.read_bytes()):raise RuntimeError('invalid seal')
 s=json.loads(SEAL.read_bytes())
 if sha(REG.read_bytes())!=s['registration_sha256']:raise RuntimeError('modified registration')
 q=json.loads(REG.read_bytes())
 if s['epic']!=E or q['epic']!=E or q['train']!=[5,18]or q['test']!=16 or q['split']!=LOCK or q['selection']!=SPLIT:raise RuntimeError('wrong target')
 if sample()[E].train!=(5,18) or sample()[E].test!=(16,):raise RuntimeError('modified assignment')
 for p,d in q['inputs'].items():
  if sha(Path(p).read_bytes())!=d:raise RuntimeError('changed file '+p)
 return q
if __name__=='__main__':register()
