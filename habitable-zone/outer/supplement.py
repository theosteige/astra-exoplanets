"""Supplement the initial archive using verified TESS-SPOC FFI products when QLP was unavailable."""
from acquire import *
import fallback,collections
from types import SimpleNamespace
ROOT=Path('supplemental')
def inputs():
 d={k:[] for k in fallback.inputs()}
 for tic,sec in d:
  m=Path(f'ffi_meta/{tic}/{sec:03d}.json')
  if not m.is_file():continue
  x=json.loads(m.read_bytes())
  assert (x['tic'],x['sector'])==(tic,sec)
  if not x['urls']:continue
  assert len(x['urls'])==1
  yield SimpleNamespace(tic=tic,sector=sec,file=x['urls'][0],role='discovery',discovery=True,method='spoc_ffi')
def get(limit):
 q=list(inputs())[:limit];print(len(q),'available',now(),flush=True)
 c=collections.Counter()
 with ThreadPoolExecutor(2)as ex:
  for x in ex.map(lambda r:get_one(r,ROOT),q):
   c[x]+=1
   if sum(c.values())%50==0:print(c,now(),flush=True)
 print('done',c,now(),flush=True)
def search_all(mode='supplement'):
 import search
 tids=sorted(set(x.tic for x in inputs() if (ROOT/str(x.tic)/f'{x.sector:03d}.npz').is_file()))
 if mode=='tglc':tids=sorted(set(int(p.parent.name) for p in Path('tglc_data').glob('*/*.npz')))
 dest=Path('survey')/mode;dest.mkdir(exist_ok=True,parents=True)
 count=0;st=time.monotonic()
 for tic in tids:
  if tic in search.EXCLUDE:continue
  f=dest/f'{tic}.csv';m=dest/f'{tic}.json'
  rows,seq=search.runone(tic,mode)
  pd.DataFrame(rows).to_csv(f,index=False)
  m.write_text(json.dumps(dict(tic=tic,mode=mode,src=sha(f.read_bytes()),clock=now(),sectors=sorted(seq),nrows=len(rows),nobs=sum(len(v[0])for v in seq.values()))))
  count+=1
  if count%25==0:print(count,tic,len(seq),len(rows),round(time.monotonic()-st,1),flush=True)
 print('done',count,now(),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='get':get(int(sys.argv[2]))
 elif sys.argv[1]=='search':search_all(*sys.argv[2:])
