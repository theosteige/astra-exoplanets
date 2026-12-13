"""Register C6 predictions and freeze the C17 test before any retrieval."""
from c17_score import discovery,E,PATH
from check_products import address
from acquire import A,LOCK,write,sha,stamp,product,sample,csv,json,io,Path
import numpy as np
C17=PATH/'c17'
DESIGN=C17/'registration.json'
DRAWS=C17/'draws.csv'
SEAL=C17/'seal.json'
def dumps(data):
 return (json.dumps(data,allow_nan=False,indent=2,sort_keys=True)+'\n').encode()
def assets():
 assert sample()[E].train==(6,) and sample()[E].test==(17,)
 assert all(str(E)not in (p['first_epic'],p['second_epic'])for p in csv.DictReader(Path('findings/pairs.csv').open()))
 assert all(str(E)!=p['epic']for p in csv.DictReader(Path('findings/identifier_hits.csv').open()))
 sources={}
 for meta in [*(A/'records'/str(E)).glob('*.json'),*(A/'checks'/str(E)).glob('*.json')]:
  if meta.name=='summary.json':continue
  q=json.loads(meta.read_bytes());source=meta.with_suffix('')
  if 'sha256' not in q:continue
  assert sha(source.read_bytes())==q['sha256']
  sources[source.name]={k:q[k]for k in ['url','sha256','size','time']}
 return sources
def seal():
 if SEAL.exists()or DESIGN.exists():raise RuntimeError('registration already exists')
 assert not any((root/f'{E}_c17.txt.gz').exists()for root in [A/'train',A/'test'])
 assert not (A/'test'/f'{E}_pdc17.fits').exists()
 draws=discovery()
 f=io.StringIO()
 np.savetxt(f,draws,delimiter=',',header='epoch_bkjd,period_d,duration_d,ingress_fraction,depth_ppm',fmt='%.16g')
 write(DRAWS,f.getvalue().encode())
 preds={str(j):np.quantile(draws[:,0]+j*draws[:,1],[.005,.025,.16,.50,.84,.975,.995]).tolist()for j in range(54,58)}
 pins=[*sorted(PATH.glob('*.csv')),DRAWS,C17/'protocol.md',Path('findings/depth_stress/trials.json'),
  Path('findings/pairs.csv'),Path('findings/identifier_hits.csv'),Path('design/ensemble.json')]
 scripts='register_212609826 verify_212609826 c17_score rotation_alias stellar_stress pixel_stress followup_clean depth_stress compare check_products joint acquire search prep'
 pins+=[Path(p+'.py')for p in scripts.split()]
 data=dict(input_sha256={str(p):sha(p.read_bytes())for p in pins},source_records=assets(),split_sha256=LOCK,epic=E,
  labels=['0.005','0.025','0.16','0.50','0.84','0.975','0.995'],predictions_bkjd=preds,
  training=6,test=17,primary=address(E,17,'mast'),secondary='https://archive.stsci.edu/hlsps/'+product(E,17),
  upload='https://exofop.ipac.caltech.edu/tess/get_file.php?id=811489')
 write(DESIGN,dumps(data))
 write(SEAL,dumps(dict(registered_utc=stamp(),sha256=sha(DESIGN.read_bytes()),claim='EPIC 212609826 17.954 d conditional forecast')))
 print('seal',sha(SEAL.read_bytes()),'registration',sha(DESIGN.read_bytes()),'predictions',preds,flush=True)
def authorized(digest):
 assert len(digest)==64 and digest==sha(SEAL.read_bytes())
 token=json.loads(SEAL.read_bytes())
 assert token['sha256']==sha(DESIGN.read_bytes())
 data=json.loads(DESIGN.read_bytes())
 assert data['split_sha256']==LOCK and data['epic']==E and data['test']==17
 assert sample()[E].train==(6,) and sample()[E].test==(17,)
 for p,q in data['input_sha256'].items():
  if sha(Path(p).read_bytes())!=q:raise RuntimeError('modified '+p)
 return data
if __name__=='__main__':seal()
