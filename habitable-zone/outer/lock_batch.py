"""Generate the held-out forecast once. All BJD TDB event centers, signed depths and
timing uncertainties are fixed using discovery observations only. Never fit a new ephemeris here.
"""
from common import *
import ast, csv, math
from collections import defaultdict
BASE=Path('prospective')
LOCK=BASE/'freeze.json'
EXCLUDED={52005579,271971130,150428135,420112589,235678745,44898913,198485881,166184428,92226327,286813592}
# Omit stars whose supposed inner-clock epoch is clearly in the wrong time system.
# No particular conversion (MJD, BJD, transcription error) is silently assumed.
EXCLUDED.update(int(row['tic']) for row in csv.DictReader(open('unusable_epochs.csv')))
CONTROL={102840239:(9,'TOI-815 b'),376353509:(18,'TOI-1648 b'),159418353:(48,'TOI-1739 b'),158002130:(26,'TOI-1180 b'),193336820:(14,'Ross 176 b')}

def sig(p):return sha(Path(p).read_bytes())
def records(p):
 with open(p,newline='') as f:return list(csv.DictReader(f))
def schedule():
 h={int(r['tic']):r for r in records('target_list.csv')}
 g={(int(r['tic']),int(r['sector'])):r for r in records('split.csv') if r['discovery']=='False' and r['role']=='test'}
 flags={(int(r['tic']),int(r['sector'])):r['history'] for r in records('prior_access.csv')}
 assert set(g)==set(flags)
 eligible={k:v for k,v in g.items() if not flags[k] and k[0] not in EXCLUDED}
 return h,eligible

def eligible(r):
 return (float(r['zc'])>4.35 and float(r['leave'])>3.25 and float(r['sap_z'])>3.4 and
         float(r['sap_dl'])>0. and .25<float(r['rr'])<2.65 and int(r['ntest'])>0 and
         (int(r['nvis'])>=3 or (int(r['nvis'])==2 and float(r['zc'])>5.65 and float(r['sap_z'])>4.50 and float(r['leave'])>3.65)))

def moments(r):
 # Conditional linear-clock uncertainty proxy, no unobserved photon times.
 events=json.loads(r['details']);d=float(r['hours'])/24.
 n=np.array([v['n'] for v in events],float)
 sx=np.array([np.hypot(v['cad_m']/1440./np.sqrt(12),d*(.045+.27/max(1.0,v['z1']))) for v in events])
 M=np.c_[np.ones(len(n)),n]/sx[:,None]
 return np.linalg.inv(M.T@M)

def build():
 h,g=schedule()
 src=records('native.csv')
 tests=[];clocks=[]
 for i,r in enumerate(src):
  tic=int(r['tic'])
  if tic in EXCLUDED or tic in CONTROL or not eligible(r):continue
  pick=[x for x in ast.literal_eval(r['tests']) if (tic,x[0])in g]
  if not pick:continue
  p,e,d,f,s=[float(r[k])for k in ['p','epoch','hours','depthgp','sign']]
  cov=moments(r);label='dip' if s>0 else'bright'
  clocks.append(dict(clock=f'{label}_{tic}_{i}',tic=tic,host=r['host'],type=label,mode=r['mode'],prior_warning=r.get('match',''),p=p,t0_bjd=e+2457000.,hours=d,depth_ppm=s*f,depth_sigma_ppm=float(r['sgp']),v00=cov[0,0],v01=cov[0,1],v11=cov[1,1],radius=float(r['rr']),flux=float(r['flux']),disc_z=float(r['zc']),disc_raw_z=float(r['rawzc']),disc_sap_z=float(r['sap_z']),drop=float(r['leave']),discovery_events=int(r['nvis'])))
  for sec,n,method,t in pick:
   assert g[tic,sec]['method']==method and abs(t-(e+n*p))<1.e-6
   tests.append(dict(clock=clocks[-1]['clock'],tic=tic,sector=sec,method=method,cycle=n,BJD_TDB=t+2457000.,timing_sigma_d=np.sqrt(np.array([1,n])@cov@np.array([1,n]))))
 # Independent extraction checks at predetermined published periods.
 timing={int(r['sector']):(float(r['start']),float(r['end']))for r in records('timetable.csv')}
 for tic,(sec,name) in CONTROL.items():
  assert (tic,sec) in g and g[tic,sec]['method']=='qlp'
  a=next(r for r in records('catalog.csv') if int(r['tic'])==tic and r['name']==name and r['source']=='planet')
  si=h[tic];p,e,d=map(float,[a['p'],a['e'],a['width']])
  dep=1.e6*(float(si['rp'])/(109.08*float(si['rad'])))**2
  cid='control_'+str(tic)
  clocks.append(dict(clock=cid,tic=tic,host=name,type='control',mode='catalog',p=p,t0_bjd=e+2457000.,hours=d,depth_ppm=dep,depth_sigma_ppm=np.nan,v00=np.nan,v01=np.nan,v11=np.nan,radius=float(si['rp']),flux=np.nan,disc_z=np.nan,disc_raw_z=np.nan,drop=np.nan,discovery_events=0))
  lo,hi=timing[sec]
  for n in range(math.ceil((lo-d/48.-e)/p),math.floor((hi+d/48.-e)/p)+1):
   tests.append(dict(clock=cid,tic=tic,sector=sec,method='qlp',cycle=n,BJD_TDB=2457000.+e+n*p,timing_sigma_d=np.nan))
 df=pd.DataFrame(clocks);obs=pd.DataFrame(tests)
 assert set(df.clock)==set(obs.clock)
 return df,obs

def astro_hash():
 # Ignore only the environment-specific prior-cache path in common.py.
 return sha(Path('common.py').read_bytes().split(b'def sha(b):',1)[1])
def verify():
 q=json.loads(LOCK.read_bytes())
 assert astro_hash()==q['astro_math_sha256']
 for k,v in q['files'].items():
  assert sig(k)==v,k
 return q

def lock():
 assert not LOCK.exists() and not Path('heldout').exists()
 BASE.mkdir(exist_ok=True);dc,dt=build()
 dc.to_csv(BASE/'clocks.csv',index=False);dt.to_csv(BASE/'tests.csv',index=False)
 cols=['unusable_epochs.csv','catalog.csv','target_list.csv','split.csv','split.sha256.json','native.csv','prior_access.csv','timetable.csv','triage.py','native.py','search.py','lock_batch.py','test_batch.py','cuts.py','acquire.py','fallback.py','prospective/protocol.md','prospective/clocks.csv','prospective/tests.csv']
 records_map={k:sig(k)for k in cols}
 counts={k:int(v)for k,v in dc.groupby('type').size().items()}
 usage={k:int(v)for k,v in dt[['tic','sector','method']].drop_duplicates().groupby('method').size().items()}
 q=dict(files=records_map,astro_math_sha256=astro_hash(),utc=now(),counts=counts,visits=usage,exclusions=sorted(EXCLUDED))
 LOCK.write_text(json.dumps(q,sort_keys=True,indent=2)+'\n')
 print(q['utc'],counts,usage,'SHA256',sig(LOCK),flush=True)
 assert verify()==q
if __name__=='__main__':
 if '--verify'in sys.argv:print(verify()['utc'],sig(LOCK))
 elif '--preview'in sys.argv:
  dc,dt=build();print(dc.groupby('type').size());print(dt.drop_duplicates(['tic','sector']).groupby('method').size())
  print(dc[dc.type=='dip'].head(15)[['tic','host','p','disc_z','disc_raw_z','drop','radius']].round(3).to_string(index=False))
 else:lock()
