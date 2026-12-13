"""Try the TESS-SPOC HLSP only for discovery sectors missing QLP.
Keep this extra discovery stream separate from the initial products and survey.
"""
import requests,re,hashlib,datetime,csv,json,sys,io,time,threading
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def digest(b):return hashlib.sha256(b).hexdigest()
st=threading.local()
def ses():
 if not hasattr(st,'session'):
  st.session=requests.Session()
  st.session.headers['User-Agent']='CoolHostSurvey/1.0 (astronomy research)'
 return st.session
def pick(tic,sec):
 tid=f'{tic:016d}';stem=f'https://archive.stsci.edu/hlsps/tess-spoc/s{sec:04d}/target/'+'/'.join(tid[i:i+4]for i in (0,4,8,12))+'/'
 path=Path('ffi_meta')/str(tic)/f'{sec:03d}.json'
 if path.exists():return json.loads(path.read_bytes())
 try:
  r=ses().get(stem,timeout=(9,25))
  if r.status_code not in (200,404):raise IOError(str(r.status_code))
  options=sorted(set(re.findall(r'href="([a-zA-Z0-9_.-]+_(?:llc|lc)\.fits)"',r.text)))
  q=dict(tic=tic,sector=sec,stem=stem,code=r.status_code,utc=utc(),urls=[stem+k for k in options if '..'not in k and tid in k])
  path.parent.mkdir(exist_ok=True,parents=True);path.write_text(json.dumps(q,indent=1))
  return q
 except Exception as err:return dict(tic=tic,sector=sec,code=str(err)[:75],urls=[])
def inputs():
 assert digest(Path('split.csv').read_bytes())==json.load(open('split.sha256.json'))['split.csv']
 stars={r['tic']:r for r in csv.DictReader(open('target_list.csv'))}
 x=[r for r in csv.DictReader(open('split.csv'))if r['discovery']=='True' and r['role']=='discovery' and r['method']=='qlp' and int(r['sector'])<=86 and Path('observations',r['tic'],f"{int(r['sector']):03d}.absent").exists()]
 return [(int(r['tic']),int(r['sector']))for r in sorted(x,key=lambda a:float(stars[a['tic']]['tmag']))]
def run(n):
 t=inputs()[:n];print('metadata checks',len(t),utc(),flush=True)
 a=Counter();ok=0
 with ThreadPoolExecutor(2)as ex:
  for j,q in enumerate(ex.map(lambda x:pick(*x),t)):
   a[q['code']]+=1;ok+=bool(q['urls'])
   if j<8 or j%100==99:print(j+1,q['tic'],q['sector'],q['code'],bool(q['urls']),ok,utc(),flush=True)
 print('available',ok,dict(a),utc(),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
