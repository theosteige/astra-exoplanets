"""Identify high-S/N resolved candidates and count unassigned multi-host alternatives.
Read archived single-row metadata, KOI ephemerides and aggregate counts only.
"""
from pathlib import Path
from collections import defaultdict,Counter
import io,math,csv,gzip,hashlib,json
D=Path(__file__).resolve().parent
T=D.parent;S=T.parent;K=S/'refs/kepler';A=S/'astra-exoplanets/habitable-zone'
def sha(b):return hashlib.sha256(b).hexdigest()
def raw(p):
 b=p.read_bytes();q=gzip.decompress(b)if p.name.endswith('.gz')else b
 m=p.with_name(p.name+('.meta'if p.parent==K else'.meta.json'))
 if m.exists():assert sha(q)==json.loads(m.read_text())['sha256']
 return q.decode()
def rows(p):
 a=raw(p)
 if '.tsv'in p.name:
  lines=[z for z in a.splitlines()if z.strip()and not z.startswith('#')]
  data=csv.DictReader([lines[0],*lines[3:]],delimiter='\t')
  for x in data:yield {v:q.strip()for v,q in x.items()}
 else:
  yield from csv.DictReader(io.StringIO(a))
def publish(name,a):
 q=io.StringIO();fields=list(dict.fromkeys(x for r in a for x in r))
 w=csv.DictWriter(q,fieldnames=fields);w.writeheader();w.writerows(a)
 (D/name).write_text(q.getvalue())
def old():
 L=set(map(str,[4472818,5514383,7517261,7747457,7908367]));cloud=defaultdict(list)
 for p in [A/'kepler/roster.csv.gz',A/'temper/roster.csv.gz',T/'sample.csv',T/'singles/roster.csv',T/'frontier/roster.csv',T/'bonus/roster.csv',T/'side/roster.csv',T/'short/metadata.csv']:
  for q in rows(p):
   L.add(q['KIC'])
   if q.get('donor'):L.add(q['donor'])
   if q['ra']and q['dec']:cloud[int(10*float(q['dec']))].append((float(q['ra']),float(q['dec']),180. if p in [T/'sample.csv',T/'singles/roster.csv']else 120.))
 return L,cloud
def distant(a,b,cloud):
 co=math.cos(math.radians(b))
 for k in range(int(10*b)-1,int(10*b)+2):
  for x,y,r in cloud[k]:
   if abs(x-a)>.15:continue
   if 3600.*math.hypot((x-a)*co,y-b)<=r:return False
 return True
def params(row,kk,a,b):
 # Berger where available. DR25 fallback for coverage estimates only.
 try:R,M,T=map(float,[b['Rad'],b['Mass'],b['Teff']]);kind='berger'
 except (KeyError,ValueError):
  try:R,M,T=map(float,[row['radius'],row['mass'],row['teff']]);kind='DR25'
  except ValueError:return None
 if not(.08<R<1.24 and .07<M<1.37 and 2600<T<6300):return None
 th=T-5780.;s=1.776+2.136e-4*th+2.533e-8*th**2-1.332e-11*th**3-3.097e-15*th**4
 L=R**2*(T/5772.)**4;P=365.256*(L/s)**.75/math.sqrt(M)
 trial=P*1.11;h=.80*1.815*R*(trial/M)**(1/3)
 c=float(row['rrmscdpp06p0']or'0')
 if c<=0:return None
 nev=float(row['dutycycle']or'0')*float(row['dataspan']or'0')/trial
 z=.81e6*(.0091577*1.6/R)**2/c*math.sqrt(nev*(h/6.)**.6)
 return dict(T=T,R=R,M=M,kind=kind,P=P,sn=z,nev=nev,nknown=len(kk),npublished=len(kk),Ncomp=a.get('Ncomp',''),outer=max(float(k['koi_period'])for k in kk),host=','.join(k['kepler_name']or k['kepoi_name']for k in kk))
def main():
 L,cloud=old();kois=defaultdict(list)
 for r in rows(K/'koi.csv.gz'):
  if r['koi_disposition']!='FALSE POSITIVE'and r['kepid']not in L:kois[r['kepid']].append(r)
 seed={o['KIC']:o for o in rows(D/'static_proposal.csv')if float(o['sn'])>=11 or float(o['T'])<3950 or int(o['nknown'])>0}
 cat={}
 for y in rows(K/'ks.csv.gz'):
  k=y['kepid']
  if k in L:cloud[int(10*float(y['dec']))].append((float(y['ra']),float(y['dec']),120.))
  if k in seed or len(kois.get(k,[]))>=1:cat[k]=y
 den={n:{o['KIC']:o for o in rows(K/(n+'.tsv.gz'))if o['KIC']in cat}for n in ['input','tempered']}
 gaia={o['KIC']:o for o in rows(T/'frontier/gkr_red.tsv')if o['KIC']in cat}
 print('seed',len(seed),'unassigned KOI',sum(len(v)>=2 for v in kois.values()),'hosts',len(kois),'missing',len(set(seed)-gaia.keys()),flush=True)
 out=[];seen=Counter()
 for k,y in cat.items():
  known=kois.get(k,[]);g=gaia.get(k,{})
  if k in L or not distant(float(y['ra']),float(y['dec']),cloud):continue
  assert k not in L
  if k in seed:plan=seed[k].copy();tier='high'
  else:
   plan=params(y,known,den['input'].get(k,{}),den['tempered'].get(k,{}))
   if plan is None:continue
   if len(known)>1:seen['multi']+=1
   else:seen['single']+=1
   if plan['nev']<3.85 or plan['sn']<3.9 or plan['T']>5100. or plan['P']>200.:continue
   if len(known)>1:tier='extra_multi'
   elif plan['T']<4250. and plan['sn']>=8.:tier='extra_single'
   else:continue
  assert len(y['st_quarters'])==17
  w=dict(KIC=k,tier=tier,TIC=g.get('TIC',''),GaiaDR3=g.get('GaiaDR3',''))
  w['2MASS']=g.get('2MASS','');w.update(y)
  w['match']=' '.join(o['kepler_name']or o['kepoi_name']for o in known)
  w['mask']=y['st_quarters'];w['ti']=','.join(str(i+1)for i,s in enumerate(w['mask'])if s=='1')
  for z in ['Gmag','BP-RP','FlagCMD','FlEBGaia','FlEBKepler','FlNSS','FlBinUnion','PhotVClass']:w[z]=g.get(z,'')
  w.update(plan);out.append(w)
 out.sort(key=lambda z:(z['tier'],int(z['KIC'])))
 print('groups',seen,Counter(q['tier']for q in out),Counter(q['nknown']for q in out))
 for q in out:
  if q['tier']!='high':print(q['KIC'],q['tier'],q.get('match'),q['kind'],round(q['P'],1),round(q['sn'],1),q['Ncomp'],q['FlEBKepler'],q['FlEBGaia'])
 publish('metadata.csv',out)
if __name__=='__main__':main()
