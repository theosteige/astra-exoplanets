"""Catalog and assignment-only triage after the paired-field survey. No observations."""
import csv,json,gzip,io,hashlib,math,random,statistics as st
from pathlib import Path
D=Path(__file__).resolve().parent;T=D.parent;S=T.parent
def read(p):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:return list(csv.DictReader(f))
def write(name,r):
 with (D/name).open('w')as f:
  z=csv.DictWriter(f,fieldnames=list(r[0]));z.writeheader();z.writerows(r)
def assigned():
 root=S/'astra-exoplanets/habitable-zone'
 blocked=set()
 for p in ['temper','kepler']:
  for mark in (root/p).rglob('prospective.json'):blocked.update(str(x['KIC'])for x in json.loads(mark.read_text())['targets'])
  for d in (S/(p+'_reserved')).iterdir():
   if d.name.isdigit():blocked.add(d.name)
  for group in (root/p).iterdir():
   if group.is_dir():blocked.update(a.name for a in group.iterdir()if a.is_dir()and a.name.isdigit())
 for n in ['resonance','interior','companion','wide','binary']:
  blocked.update(t['KIC']for t in read(T/n/'roster.csv'))
 return blocked
def initial():
 parents=read(T/'interior/all_host_metadata.csv.gz');guard=assigned()
 w={v['KIC']:v for v in read(T/'wide/menu.csv')}
 programs=['resonance','interior','companion','wide','binary']
 old={n:{v['KIC']:v for v in read(T/n/f)}for n,f in zip(programs,['metadata.csv','metadata.csv','identity.csv','identity.csv','pairs.csv'])}
 veto=[]
 for n in ['resonance','interior','companion','wide','binary']:veto+=read(T/n/'roster.csv')
 def dist(a,b):return math.hypot((float(a['ra'])-float(b['ra']))*math.cos(math.radians(float(a['dec']))),float(a['dec'])-float(b['dec']))*3600.
 data=[v for v in (T/'interior/static/furlan2.tsv').read_text().splitlines()if v.strip()and not v.startswith('#')]
 ao={str(int(t['KIC'])):t for t in csv.DictReader([data[0]]+data[3:],delimiter='\t')}
 planet=read(S/'refs/kepler/koi.csv.gz')
 out=[]
 for t in parents:
  k=t['KIC'];o=ao.get(k,{})
  if k in guard or t['excluded']=='True'or float(t['nearest'])<126. or int(t['trainq'])<9 or int(t['testq'])<3 or float(t['prv'])>210. or float(t['sn16'])<7.:continue
  prior=' '.join(n for n in programs if k in old[n])
  if float(t['blocked'])<125.5 and not(prior=='resonance'and t['blocker']==k):continue
  if min(dist(t,v)for v in veto)<126.:continue
  z=[v for v in planet if v['kepid']==k and v['koi_disposition']!='FALSE POSITIVE']
  if not z:continue
  if not any(v['koi_disposition']=='CONFIRMED'for v in z)and len(z)<2:continue
  flags=w.get(k,{}).get('flags','')
  f=old['resonance'].get(k,{}).get('flags','')
  if 'guard'in f or 'crowd'in f:continue
  if float(t['known_max']or 999)>7.:continue
  notes=' '.join(q for q in [flags,f]if q)
  out.append(dict(KIC=k,name=t['kepler_name']or t['kepoi_name'],ra=t['ra'],dec=t['dec'],Pmin=float(t['prv']),Pmax=float(t['pem']),Teff=float(t['Teff']),Rad=float(t['Rad']),Mass=float(t['Mass']),kp=float(t['kepmag']),ruwe=float(t['RUWE']),sn16=float(t['sn16']),nanchor=len(z),nconfirmed=sum(v['koi_disposition']=='CONFIRMED'for v in z),periods=' '.join(v['koi_period']for v in z),hours=' '.join(v['koi_duration']or '5.'for v in z),imaging=o.get('Tel','').strip(),AOcompanions=o.get('Nc','').strip(),old_sep=float(t['nearest']),nearest_program=float(t['blocked']),nearest_id=t['blocker'],check_prior=prior,warnings=notes,train=t['train'],test=t['test'],duty=float(t['dutycycle']),span=float(t['dataspan']),cdpp3=float(t['rrmscdpp03p0']),cdpp6=float(t['rrmscdpp06p0']or 999),cohort=t['survey']))
 return out
def weight(t,N=1024):
 rng=random.Random(int(t['KIC'])+560)
 train=set(map(int,t['train'].split()));test=set(map(int,t['test'].split()))
 assert train.isdisjoint(test)
 cal=[(int(v['q']),float(v['start'])+.7,float(v['end'])-.7)for v in read(T/'binary/calendar.csv') if int(v['q'])in train|test]
 windows=sum(b-a for _,a,b in cal);anchors=list(map(float,t['periods'].split()));durations=list(map(float,t['hours'].split()))
 mask=min(.6,sum(max(h,1.)*2.8/(24.*a)for h,a in zip(durations,anchors)))
 live=min(.96,.95*t['duty']*t['span']/windows)*(1.-mask)
 r=t['Rad'];m=t['Mass'];TR=.00465047*r/(m*(max(anchors)/365.256)**2)**(1/3.)
 phi=lambda u:.5*math.erfc(-u/math.sqrt(2.))
 prop=[[],[],[]];ratio=[];hi=[];amplitude=[];use=[];gscore=[];gp=[]
 for i in range(N):
  p=t['Pmin']*(t['Pmax']/t['Pmin'])**rng.random()
  if any(max(p/q,q/p)<1.22 for q in anchors):continue
  epoch=rng.random();d,h=[],[]
  for j,a,b in cal:
   n=math.floor(b/p+epoch)-math.floor(a/p+epoch)
   seq=d if j in train else h
   seq.extend(j for w in range(n)if rng.random()<live)
  sn=.00465047*r/(m*(p/365.256)**2)**(1/3.)
  f=math.radians(1.8 if t['nanchor']>1 else 5.)
  dh=TR*(2.*rng.random()-1.)
  geom=phi((sn-dh)/f)-phi((-sn-dh)/f)
  cover=len(d)>=4 and len(set(d))>=3 and len(h)>=3 and len(set(h))>=2
  use.append(cover)
  impact=rng.uniform(.1,.90);duration=1.816*r*(p/m)**(1./3.)*math.sqrt(1.-impact**2)
  noise=t['cdpp3']*(t['cdpp6']/t['cdpp3'])**max(0.,min(1.,math.log(duration/3.)/math.log(2.)))
  q0=.66e6*(.0091577/r)**2/noise
  for j,rp in enumerate([1.3,1.6,2.3]):
   q=q0*rp**2
   ok=cover*phi(q*math.sqrt(len(d))-7.5)*phi(q*math.sqrt(len(h))-4.7)
   prop[j].append(ok)
   if j==1:amplitude.append(q*math.sqrt(len(h)));gp.append(geom)
 scores=[sum(a*b for a,b in zip(seq,gp))/N for seq in prop]
 return dict(cal_fraction=sum(use)/N,live=live,zt16_median=st.median(amplitude),zt16_upper=sorted(amplitude)[int(len(amplitude)*.9)],**{f'joint{size}':sum(row)/N for size,row in zip([13,16,23],prop)},geo_rocky=.075*sum(scores[:2]),geo_total=.075*sum(scores[:2])+.07*scores[-1])
if __name__=='__main__':
 x=initial()
 for t in x:t.update(weight(t))
 x.sort(key=lambda t:-(t['geo_rocky']+.65*t['geo_total']))
 write('potential.csv',x)
 print('Static list',len(x),'prior metadata only',sum(bool(q['check_prior'])for q in x))
 for t in x[:20]: print(t['KIC'],t['name'],round(t['Pmin'],1),*[round(t[n],4)for n in ['cal_fraction','joint16','joint23','geo_rocky','geo_total']],t['check_prior'],t['warnings'],t['imaging'],t['AOcompanions'])
