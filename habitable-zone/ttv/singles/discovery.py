"""One chronological discovery split, integrity checks and offline replay only."""
from pathlib import Path
import json,csv,io,sys,datetime,hashlib,re,argparse,time
R=Path(__file__).resolve().parent
D=R/'train'
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(Path(p).read_text())
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,v):
 with p.open('x')as f:f.write(json.dumps(v,indent=1,allow_nan=False)+'\n')
def check():
 assert __debug__
 assert digest(R/'allocation.json')==(R/'allocation.sha256').read_text().split()[0]
 a=load(R/'allocation.json')
 for p,h in a['sealed'].items():assert digest(R/p)==h,p
 assert a['source']=='J/ApJS/225/9/table3'and a['discovery']=='<1090'and a['reserve']=='>=1090'
 return a
COLS='KOI,N,tn,O-C,e_O-C,f_O-C,Out,Over,TDV,e_TDV,f_TDV,TPV,e_TPV,f_TPV'.split(',')
def query(q):return {'-source':'J/ApJS/225/9/table3','-out':','.join(COLS),'-out.max':'unlimited','KOI':','.join(q),'tn':'<1090'}
def parse(b,q):
 assert b'#ERROR'not in b and b'#Name: J/ApJS/225/9/table3'in b
 lines=[s for s in b.decode().splitlines()if s.strip()and not s.startswith('#')]
 tab=list(csv.reader(lines,delimiter='\t'))
 assert len(tab[0])==len(COLS) and set(tab[0])==set(COLS) and len(tab)>=4
 out=[]
 for rec in tab[3:]:
  assert len(rec)==len(COLS)
  v=dict(zip(tab[0],[z.strip()for z in rec]))
  assert v['KOI']in q and 0<=int(v['N'])<=2503 and 0.<float(v['tn'])<1090.
  assert int(v['Out'])in range(64)and v['Over']in ('0','1')
  out.append(v)
 assert set(r['KOI']for r in out)==set(q)
 assert len(set((r['KOI'],r['N'])for r in out))==len(out)
 return out
def path(i):
 p=D/f'{i:02}.tsv'
 return p,Path(str(p)+'.meta.json')
def retrieve(release,a):
 import requests
 assert re.fullmatch('[0-9a-f]{40}',release or '')
 D.mkdir(exist_ok=False)
 save(D/'started.json',dict(utc=now(),remote=release,allocation=digest(R/'allocation.json')))
 for i,q in enumerate(a['batches']):
  p,m=path(i)
  for attempt in range(3):
   try:
    start=now()
    v=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params=query(q),timeout=(8,40),headers={'User-Agent':'PublicSurveyResearch/1.0 Public Kepler timing survey'})
    v.raise_for_status();b=v.content;break
   except requests.RequestException:
    if attempt==2:raise
    time.sleep(2.)
  d=dict(requested=start,received=now(),url=v.url,size=len(b),sha256=hashlib.sha256(b).hexdigest(),allowed=q,lock=digest(R/'allocation.json'))
  try:z=parse(b,q)
  except Exception:
   save(D/'quarantine.json',d);raise RuntimeError('Invalid filtered response, no additional batches authorized')
  with p.open('xb')as w:w.write(b)
  save(m,d)
  print(i,len(q),len(z),flush=True)
def result(a):
 assert not (D/'quarantine.json').exists()
 start=load(D/'started.json');assert start['allocation']==digest(R/'allocation.json')
 allrows=[]
 for i,q in enumerate(a['batches']):
  p,m=path(i);d=load(m)
  assert d['allowed']==q and d['lock']==digest(R/'allocation.json')and d['sha256']==digest(p)
  allrows.extend(parse(p.read_bytes(),q))
 assert len(set((r['KOI'],r['N'])for r in allrows))==len(allrows)
 allrows.sort(key=lambda r:(float(r['KOI']),int(r['N'])))
 g=io.StringIO();w=csv.DictWriter(g,fieldnames=COLS);w.writeheader();w.writerows(allrows)
 payload=g.getvalue().encode()
 return payload,dict(count=len(allrows),sources={p.name:digest(p)for p in sorted(D.iterdir())},sha256=hashlib.sha256(payload).hexdigest(),maximum=max(float(r['tn'])for r in allrows))
def run():
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['online','replay','check']);p.add_argument('--release')
 v=p.parse_args();a=check()
 if v.mode=='check':
  print('Allocation verified',digest(R/'allocation.json'),len(a['allowed']));return
 if v.mode=='online':retrieve(v.release,a)
 b,j=result(a)
 if v.mode=='online':
  with (R/'discovery.csv').open('xb')as f:f.write(b)
  save(R/'acquired.json',j)
 else:assert b==(R/'discovery.csv').read_bytes() and j==load(R/'acquired.json')
 print('Verified',j['count'],j['maximum'],j['sha256'])
if __name__=='__main__':run()
