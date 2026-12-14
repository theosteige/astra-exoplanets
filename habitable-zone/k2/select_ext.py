"""Seal a separate single-campaign sample, with prospective external or blocked test data."""
from extended_stars import *
from rank_k2 import priors,bounds
from collections import defaultdict
import math
def historical(epics):
 from discover import catalog
 p,q=catalog()
 with p.open()as f:
  rows=[]
  for a in csv.DictReader(f):
   name=a['epic_hostname'].strip().replace('EPIC ','')
   if not name.isdigit()or int(name)not in epics:continue
   x={k:a[k]for k in 'pl_name epic_candname tic_id disposition default_flag pl_orbper pl_tranmid pl_trandur pl_rade'.split()}
   rows.append(dict(epic=int(name),**x))
 return rows,q
def pack(rows):
 z=io.StringIO();w=csv.DictWriter(z,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 return z.getvalue().encode()
def select(stage,limit=8000):
 d=Path('design')/stage;d.mkdir(exist_ok=True,parents=True)
 lock=d/'split.json'
 if lock.exists():raise RuntimeError('existing split')
 q=Path('tmp/unique.csv');tab=list(csv.DictReader(q.open()))
 batch=sorted((A/'extension').glob('tic_*.gz'));st,meta=extra(batch)
 old=sample();dup=set(old);dup_g={r.Gaia for r in old.values()if r.Gaia}
 if stage=='external':tab=[r for r in tab if int(r['TESS'])>0]
 elif stage=='blocked':tab=[r for r in tab if int(r['TESS'])==0]
 else:raise ValueError(stage)
 ids=[int(x['tid'])for x in tab]
 if not all(i in st for i in ids):raise RuntimeError('missing TIC data')
 known={r.tid for r in old.values()};gseen=set();chosen=[];counts=Counter()
 if stage=='blocked':
  from acquire_ext import ext_sample
  previous=ext_sample('external')
  known.update(str(r.tid)for r in previous.values())
  dup.update(previous)
  dup_g.update(r.Gaia for r in previous.values()if r.Gaia)
 for row in tab:
  e=int(row['epic']);tid=int(row['tid']);c=int(row['camp']);a=st[tid]
  if e in dup or str(tid)in known or (a['GAIA']and a['GAIA']in dup_g):counts['repeat']+=1;continue
  r=SimpleNamespace(epic=e,origin='HU'if row['R']else'EPIC',r=float(row['r']),t=float(row['t']),mass=float(row['mass']),tm_name=row['tm_name'])
  r.lum=r.r**2*(r.t/5772.)**4
  pri=priors(r,{k:(v if v is not None else '')for k,v in a.items()})
  R,M,T,L=pri['radius'],pri['m'],pri['teff'],pri['L']
  if 'giant'in pri['flags']or 'luminous'in pri['flags']or 'duplicate'in pri['flags']:counts['evolved']+=1;continue
  if not(.075<R<.56 and .075<M<.63 and 2550<T<4150 and .0003<L<.075):counts['stellar']+=1;continue
  if not row['tm_name']or a['GAIA']in gseen:counts['identity']+=1;continue
  if a['GAIA']:gseen.add(a['GAIA'])
  periods=[365.256*(L/z)**.75/M**.5 for z in bounds(T)]
  if periods[0]>62:counts['warm']+=1;continue
  kp=float(row['mag']);dur=1.815*R*(periods[1]/M)**(1/3)
  depth=1.e6/(R*109.076)**2
  z=depth/math.hypot(70.,100*10**(.247*(kp-12)))*math.sqrt(dur/.49*68/periods[1])
  blend=float(a['contratio']or 0)
  score=math.log(min(z,35.))-.20*max(0.,kp-15)-.40*math.log1p(min(8.,blend))+.22*int(pri['stellar']=='TIC')+.55*int(c==11)+1.9*int(row['known']=='True')
  if stage=='blocked'and (periods[0]>37 or kp>17.4 or pri['stellar']=='EPIC' or float(a['plx']or 0)<2. or blend>.80):counts['blocked_triage']+=1;continue
  # Campaign 11 has two standalone K2SFF products. Use the longer campaign
  # as the discovery interval. The earlier subcampaign stays untouched.
  group='paired11'if c==11 else stage
  entry=dict(epic=e,tid=tid,Gaia=a['GAIA'],tm_name=row['tm_name'],ra=row['ra'],dec=row['dec'],camp=c,
     train=(112 if c==11 else 102 if c==10 else c),test=('111'if c==11 else 'external'if group=='external'else'blocked'),
     kind=group,TESS=int(row['TESS']),first_tess=row['min'],last_tess=row['max'],known=row['known'],flags=pri['flags'],
     mag=kp,Tmag=a['Tmag'],r=R,mass=M,t=T,lum=L,origin=pri['stellar'],d=a['d'],blend=a['contratio'],prv=periods[0],prg=periods[1],pmg=periods[2],pem=periods[3],
     pmin=max(1.7,periods[0]*.78),pmax=min(periods[3]*1.20,76.),dur_h=dur,depth1=depth,snr1=z,score=score)
  chosen.append(entry);known.add(str(tid))
 chosen.sort(key=lambda z:-z['score']);chosen=chosen[:limit]
 star_ids={x['epic']for x in chosen}
 hist,qmeta=historical(star_ids)
 out={'sample.csv':pack(chosen),'history.csv':pack(hist)if hist else b'epic,pl_name\n'}
 for f,b in out.items():write(d/f,b)
 mt=dict(n=len(chosen),universe=len(tab),selection=counts,split=stage,utc=stamp(),files={i:sha(b)for i,b in out.items()},known=qmeta,query='TIC catalog by ID with Mast.Catalogs.Filtered.Tic.Rows. No TESS photometry retrieved.',policy='For EPIC campaign 11, use campaign 112 as training and keep campaign 111 sealed. Otherwise, external uses all K2SFF times and requires separately frozen external observations. Blocked retains BKJD in [first + 28, first + 47) for a separate timing test, with the photometric values removed before storage. Any discovery claim requires independent archive evidence beyond a single K2 campaign.',telescope='Kepler K2',product='K2SFF v1 default aperture',parent_lock=LOCK)
 write(lock,(json.dumps(mt,indent=2)+'\n').encode());print(sha(lock.read_bytes()),len(chosen),stage,counts,Counter(q['kind']for q in chosen),Counter(q['known']for q in chosen))
if __name__=='__main__':select(sys.argv[1],*map(int,sys.argv[2:]))
