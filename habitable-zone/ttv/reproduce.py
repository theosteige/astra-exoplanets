"""Rebuild the Kepler timing experiment offline from immutable public inputs.

Default runs the integrity, discovery join, synthetic forecast and (only when
already present) archived test checks. --full adds the discovery scans,
nonlinear fits, prediction regeneration and short stability experiment.
--extensions repeats the single-KOI survey, stress and post-test diagnostics.
Python 3.12, no network. All recomputation takes place in a temporary copy.
"""
from pathlib import Path
import argparse,os,sys,subprocess,tempfile,json,hashlib,shutil,time,csv,io
R=Path(__file__).resolve().parent
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
load=lambda p:json.loads(Path(p).read_text())
EXPECTED='6b36fe5976f861fa5445601cd06b069ae9bfb846b30b704c498456b3b68293e7'
def check():
 assert __debug__
 if (R/'MANIFEST.sha256').exists():
  for line in (R/'MANIFEST.sha256').read_text().splitlines():
   h,p=line.split('  ',1);assert sha(R/p)==h,p
 assert sha(R/'pre296/lock.json')==EXPECTED
 q=load(R/'pre296/lock.json')
 for n,h in q['inputs'].items():assert sha(R/n)==h,n
 for n,h in q['sealed'].items():assert sha(R/'pre296'/n)==h,n
 assert q['split_sha256']==sha(R/'split.json')==load(R/'acquired.json')['split']
 assert (R/'pre296/lock.sha256').read_text().split()[0]==EXPECTED
 assert load(R/'acquired.json')['discovery_sha256']==sha(R/'discovery.csv')
 for rel in ['metadata/shape.tsv',*[str(p.relative_to(R))for p in (R/'metadata').glob('flags_*.tsv')]]:
  assert sha(R/rel)==load(R/(rel+'.meta.json'))['sha256']
 files=[*q['inputs'],'metadata/shape.tsv','metadata/shape.tsv.meta.json','metadata/all_koi.csv','joint.py','eccentric.py','exactnull.py','stability.py']
 single=load(R/'singles/allocation.json')
 assert sha(R/'singles/allocation.json')=='6ead0943fbc80de41d9da99974cfbb336a007ce15da2694c011afed7c4fae0e7'
 for n,h in single['inputs'].items():assert sha(R/n)==h,n
 for n,h in single['sealed'].items():assert sha(R/'singles'/n)==h,n
 assert sha(R/'singles/discovery.csv')==load(R/'singles/acquired.json')['sha256']
 assert sha(R/'test296/result.json')==load(R/'post296.json')['previous']
 files+=['post296.py','power296.py','hz296.py','single_scan.py','single_fit.py','single_stress.py','triple1512.py','metadata/k1512_triple.html.meta.json','proposal/capacity.csv']
 return sorted(set(files))
def equivalent(a,b,tol=2e-7):
 if isinstance(a,dict):return a.keys()==b.keys()and all(equivalent(a[k],b[k],tol)for k in a)
 if isinstance(a,list):return len(a)==len(b)and all(equivalent(i,j,tol)for i,j in zip(a,b))
 if isinstance(a,(float,int))and isinstance(b,(float,int)):
  return a==b or(abs(a-b)<=tol*(1+abs(a)))or(a!=a and b!=b)
 return a==b
start=time.monotonic()
def launch(work,command,env):
 # Deny outbound requests even if a mandatory discovery input goes missing.
 boot='''import sys,runpy,os
def offline(event,args):
 if event.startswith("socket.") and event not in ("socket.__new__",):raise RuntimeError("network disabled for replay")
sys.addaudithook(offline)
sys.path.insert(0,os.getcwd())
sys.path.insert(0,os.path.dirname(os.path.abspath(sys.argv[1])))
sys.argv=sys.argv[1:]
runpy.run_path(sys.argv[0],run_name="__main__")'''
 cmd=[sys.executable,'-B','-c',boot,*command.split()]
 z=subprocess.run(cmd,cwd=work,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 if z.returncode:print(z.stdout.decode()[-3500:],flush=True);z.check_returncode()
 return z.stdout
def compare(work,out,exact):
 p=work/out;orig=R/out
 if out=='acquired.json':
  a=load(p);b=load(orig);a.pop('utc');b.pop('utc');assert a==b
  return 'source-identical'
 if sha(p)==sha(orig):return 'exact'
 if exact:raise AssertionError('byte difference '+out)
 if p.suffix=='.json':
  assert equivalent(load(p),load(orig)),out;return 'numeric'
 if p.suffix=='.csv':
  def data(f):
   def row(v):
    try:return float(v)
    except ValueError:return v
   with f.open() as stream:return [[row(z)for z in line]for line in csv.reader(stream)]
  assert equivalent(data(p),data(orig)),out;return 'numeric'
 raise AssertionError(out)
def run(work,env,files,full,exact,extensions):
 for n in files:
  # Outputs have to be regenerated before they may be read.
  if n.endswith(('.csv','.json'))and '/'not in n and n not in ('sample.csv','published.csv','split.json'):continue
  p=work/n;p.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(R/n,p)
 (work/'pre296').mkdir()
 stages=[('acquire.py','discovery.csv acquired.json'),('ancillary.py','flags.csv'),('flag_audit.py','flag_audit.csv')]
 if full:
  stages+=[('periodogram.py','oscillations.csv'),('joint.py','joint.csv'),('dynamical.py base','dynamics_base.csv'),('dynamical.py clean','dynamics_clean.csv'),('eccentric.py','eccentric.csv injections.csv'),('stress.py','stress.json'),('exactnull.py','exactnull.json'),('challenge.py','challenge.json'),('prediction_capacity.py','model_power.json'),('transit_power.py','transit_capacity.json'),('minority.py','minority.json'),('full296.py','full296.json'),('chopping.py','chopping.json'),('quality.py','quality.json'),('forward296.py','forward296.json'),('test_sources.py','test_sources.json'),('make296.py','pre296/prediction.json pre296/forecast.csv'),('stability.py','stability.json')]
 for command,outputs in stages:
  launch(work,command,env)
  methods=[compare(work,o,exact)for o in outputs.split()]
  print(round(time.monotonic()-start,2),command,' '.join(methods),flush=True)
 # Signed quantities, never the freshly built replacements, are used below.
 shutil.copytree(R/'pre296',work/'pre296',dirs_exist_ok=True)
 launch(work,'pre296/transport.py check',env)
 x=launch(work,'pre296/test_fixtures.py',env);assert equivalent(json.loads(x),load(R/'pre296/fixtures.json'))
 print('Signed predictions and all synthetic controls match.',flush=True)
 if (R/'test296/result.json').is_file():
  shutil.copytree(R/'test296',work/'test296')
  observed=launch(work,'pre296/transport.py replay',env)
  assert equivalent(json.loads(observed),load(R/'test296/result.json')['results'])
  print('Offline observation replay',json.loads(observed)['status'])
 else:raise ValueError('Missing archived test result')
 shutil.copytree(R/'singles',work/'singles',ignore=shutil.ignore_patterns('screen.json','profiles.json','profiles_extra.json','stress.json','triple1512.json'))
 launch(work,'singles/discovery.py replay',env)
 print('Single-KOI source replay matches.',flush=True)
 if extensions:
  extra=(R/'singles/profile_extra_jobs.txt').read_text().strip()
  stages=[('hz296.py','hz296.json'),('power296.py','power296.json'),('post296.py','post296.json'),('single_scan.py --controls','single_controls.json'),('single_fit.py --controls','profile_controls.json'),('single_scan.py --science','singles/screen.json'),('single_fit.py --science','singles/profiles.json'),('single_fit.py --science --which '+extra,'singles/profiles_extra.json'),('single_stress.py','singles/stress.json'),('triple1512.py','singles/triple1512.json')]
  for cmd,out in stages:
   launch(work,cmd,env)
   print(round(time.monotonic()-start,2),out,compare(work,out,exact),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--full',action='store_true');p.add_argument('--exact',action='store_true');p.add_argument('--extensions',action='store_true')
 args=p.parse_args();files=check();print('Integrity verified. Starting offline replay.',flush=True)
 env=os.environ.copy()
 for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):env[k]='1'
 env.setdefault('OLD','.')
 with tempfile.TemporaryDirectory(dir=R,prefix='.ttv-')as d:run(Path(d),env,files,args.full,args.exact,args.extensions)
 print('Completed.',round(time.monotonic()-start,2))
