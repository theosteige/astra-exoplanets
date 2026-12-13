"""Lock SPECULOOS-3 trial predictions before time series acquisition."""
import csv,json,math,datetime,hashlib,sys
from pathlib import Path
S=Path('speculoos');L=S/'freeze.json';T=230741378
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,rows):
 with open(p,'w',newline='')as h:
  z=csv.DictWriter(h,fieldnames=list(rows[0]));z.writeheader();z.writerows(rows)
def cov(x):
 d=x['hours']/24.;v=[]
 for e in json.loads(x['details']):
  sig2=(e['cad_m']/1440)**2/12+(d*(.045+.27/max(1.,e['z1'])))**2
  v.append((e['n'],1./sig2))
 a=sum(w for n,w in v);b=sum(n*w for n,w in v);c=sum(n*n*w for n,w in v);det=a*c-b*b
 return c/det,-b/det,a/det
def run():
 assert not L.exists() and not (S/'inputs').exists()
 src='deeper/survey/230741378.json';data=json.loads(Path(src).read_bytes())
 assert data['sectors']==[41,55,82]
 inp=[]
 for s in data['sectors']:
  f=Path('observations')/str(T)/f'{s:03d}.json'
  if not f.is_file():f=Path('supplemental')/str(T)/f'{s:03d}.json'
  m=json.loads(f.read_bytes());assert m['extracted_sha']==digest(f.with_suffix('.npz'))
  inp.append(m)
 (S/'discovery.json').write_text(json.dumps(inp,sort_keys=True,indent=2)+'\n')
 times=[];rows=[]
 for j,x in enumerate(data['screen']):
  if x['zc']<5.50:continue
  v00,v01,v11=cov(x)
  rows.append(dict(clock=('dip_'if x['sign']>0 else'bright_')+str(j),tic=T,type='dip'if x['sign']>0 else'bright',p=x['p'],t0_bjd=2457000.+x['epoch'],depth_ppm=x['sign']*x['depthgp'],hours=x['hours'],v00=v00,v01=v01,v11=v11,disc_z=x['zc'],sap_z=x['sap_z'],rr=x['rr'],flux=x['flux']))
 rows.append(dict(clock='SPECULOOS-3_b',tic=T,type='control',p=.71912603,t0_bjd=2459790.58344,depth_ppm=1.e6*(.977/(109.08*.123))**2,hours=.456,v00='',v01='',v11='',disc_z='',sap_z='',rr=.977,flux=''))
 for q in rows:
  p=q['p'];e=q['t0_bjd']
  for n in range(math.ceil((2459250.-e)/p),1+math.floor((2461450.-e)/p)):
   sig=math.sqrt(q['v00']+2*n*q['v01']+n*n*q['v11'])if q['type']!='control'else''
   times.append(dict(clock=q['clock'],cycle=n,center_BJD_TDB=e+n*p,timing_sigma_d=sig))
 write(S/'clocks.csv',rows);write(S/'events.csv',times)
 k=['speculoos/'+f for f in ['protocol.md','abstract.json','discovery.json','clocks.csv','events.csv']]+[src,'deeper/selection.sha256.json','deep_kernel.py','deep_scan.py','freeze_spec.py','triage.py','test_batch.py','acquire.py','cuts.py','prospective/protocol.md','split.sha256.json']
 doc=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),tic=T,holdout_tess=[75],archive='10.5281/zenodo.10842634',ground_rule='lc_*.csv',files={name:digest(name)for name in k})
 L.write_text(json.dumps(doc,indent=2,sort_keys=True)+'\n')
 print(doc['utc'],len(rows),len(times),digest(L))
def verify():
 m=json.loads(L.read_text())
 for f,v in m['files'].items():assert digest(f)==v,f
 return m
if __name__=='__main__':
 if '--verify'in sys.argv:print(verify()['utc'],digest(L))
 else:run()
