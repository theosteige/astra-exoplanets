"""Bright longer-period cohort. Freeze eligibility and overlap exclusions before new downloads."""
import os,csv,gzip,json,collections,hashlib,datetime,math,time,sys
from pathlib import Path
from overlap import read,digest
LATE=Path('late');LOCK=LATE/'roster.json'
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(f,records):
 with (LATE/f).open('w',newline='')as h:
  x=csv.DictWriter(h,fieldnames=list(records[0]));x.writeheader();x.writerows(records)
def plan():
 assert not LOCK.exists() and not(LATE/'native').exists()
 LATE.mkdir(exist_ok=True)
 sky={int(x['tic']):x for x in read('target_list.csv')}
 reject=set(json.loads(Path('deeper/selection.sha256.json').read_bytes())['excluded'])|{int(r['tic'])for r in read('deeper/stars.csv')}
 eligible={int(x['tic'])for x in read('prior_access.csv')if not x['history']}
 selected={a:h for a,h in sky.items()if a in eligible and a not in reject and float(h['tmag'])<=12.0 and int(h['discover_n'])>=4 and h['source']in ('planet','toi','raven_vet')}
 # Compare all sky directions, without requiring shared sectors. Allow a motion buffer from 2000 to 2027.
 decbin=collections.defaultdict(list)
 for a,h in selected.items():decbin[math.floor(float(h['dec']))].append((a,float(h['ra']),float(h['dec'])))
 ncheck=collections.Counter();exclude=[]
 def near(tag,ident,ra,dec,pmra=0,pmdec=0):
  a,d=float(ra),float(dec)
  if not math.isfinite(a+d):return
  ncheck[tag]+=1
  buf=math.hypot(float(pmra or 0),float(pmdec or 0))*.027
  if not math.isfinite(buf):buf=0.
  for band in range(math.floor(d)-1,math.floor(d)+2):
   for t,x,y in decbin[band]:
    sep=3600.*math.hypot(math.remainder(x-a,360.)*math.cos(math.radians((d+y)*.5)),d-y)
    if tag in ('own','historic') and str(ident)==str(t):continue
    if sep<105.+buf:exclude.append(dict(tic=t,other=ident,source=tag,separation_arcsec=sep,margin_arcsec=105.+buf))
 for k,h in sky.items():near('own',k,h['ra'],h['dec'])
 catalogs=['../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv']
 for name in catalogs:
  with (gzip.open(name,'rt')if name.endswith('.gz')else open(name))as h:
   for x in csv.DictReader(h):
    near(name,x.get('tic',x.get('source_id')),x.get('ra16',x.get('ra')),x.get('dec16',x.get('dec')),x.get('pmra'),x.get('pmdec'))
 for g in Path(os.environ['HISTORIC_LC']).iterdir():
  if not g.is_dir()or not g.name.isdecimal():continue
  f=next((f for f in g.glob('*.json') if f.stem.isdecimal()),None)
  if f:
   m=json.loads(f.read_bytes())
   if m.get('RA_OBJ') is not None and m.get('DEC_OBJ')is not None:near('historic',g.name,m['RA_OBJ'],m['DEC_OBJ'])
 keep=set(selected)-{v['tic']for v in exclude}
 stars=sorted((selected[t]for t in keep),key=lambda h:(h['source']!='planet',-float(h['priority'])))
 visits=[x for x in read('split.csv') if int(x['tic'])in keep and x['role']=='discovery'and x['discovery']=='True']
 missing=[x for x in visits if x['method']=='2min'and not Path('observations',x['tic'],f"{int(x['sector']):03d}.npz").is_file()]
 save('stars.csv',stars);save('downloads.csv',missing)
 inputs=['split.csv','prior_access.csv','target_list.csv','deeper/selection.sha256.json','deeper/stars.csv','late_roster.py','late/stars.csv','late/downloads.csv']
 doc=dict(utc=utc(),initial=len(selected),n=len(stars),planned=len(visits),native=len(missing),compared=dict(ncheck),excluded=exclude,catalog_sha256={k:digest(k)for k in catalogs},files={k:digest(k)for k in inputs})
 LOCK.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')
 print('eligible',len(selected),'excluded',exclude,'active',len(stars),'visits',len(visits),'missing',len(missing),'sky',ncheck,digest(LOCK),flush=True)
def check():
 q=json.loads(LOCK.read_bytes())
 for k,v in q['files'].items():assert digest(k)==v,k
 return q
def get():
 import acquire
 from types import SimpleNamespace
 t=check();eligible=read('late/downloads.csv')
 def one(x):
  assert x['role']=='discovery'and x['discovery']=='True'and x['method']=='2min'
  return acquire.get_one(SimpleNamespace(**x),LATE/'native')
 c=collections.Counter()
 with acquire.ThreadPoolExecutor(2)as pool:
  for i,status in enumerate(pool.map(one,eligible),1):
   c[status]+=1
   if i%50==0:print(i,c,utc(),flush=True)
 print('completed',c,utc())
if __name__=='__main__':
 if sys.argv[1]=='plan':plan()
 elif sys.argv[1]=='get':get()
 elif sys.argv[1]=='check':print(check()['utc'],digest(LOCK))
