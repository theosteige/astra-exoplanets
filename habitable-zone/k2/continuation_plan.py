"""Second pass on repeats, restricted to the original discovery campaigns.

No photometric file is read here. Prior checks of some of these same discovery
exposures are allowed and do not count as independent recovery.
"""
from acquire import D, LOCK, sample, write, stamp, sha
from rank_k2 import bounds, stellar, priors
from pathlib import Path
from collections import Counter
import math, csv, io, json

OUT=D/'everest2'
PRIOR={211705744,211756629,212609826,211840179,211693763,212563954,211904757,247458708,234047086}
FILES=[D/'split.json', D/'stellar.csv', D/'everest/split.json', D/'everest/sample.csv',
       Path('findings/pairs.csv'),Path('findings/identifier_hits.csv')]
def csv_bytes(rows):
 f=io.StringIO(); writer=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
 writer.writeheader(); writer.writerows(rows)
 return f.getvalue().encode()

def selection():
 a=sample(); st=stellar()
 previous={int(q['epic'])for q in csv.DictReader((D/'everest/sample.csv').open())}
 veto={int(q['epic'])for q in csv.DictReader(open('findings/identifier_hits.csv'))}
 close=set()
 for q in csv.DictReader(open('findings/pairs.csv')):
  if float(q['sep_arcsec'])<24 or any(q[x]for x in ('first_reserved_second_training','second_reserved_first_training','same_tic','same_2mass','same_gaia')if q[x]!='False'):
   close.update(int(q[k])for k in ('first_epic','second_epic'))
 out=[]; exclusions=[]
 for e,r in a.items():
  if e in previous|veto|PRIOR or r.known=='True' or not r.test or r.control or 16 in r.train:continue
  s=st.get(e)
  if not s or not s['GAIA'] or not r.tm_name:continue
  pri=priors(r,s);R,M,T,L=pri['radius'],pri['m'],pri['teff'],pri['L']
  if not(.075<R<.61 and .075<M<.69 and 2470<T<4110 and .0002<L<.09):continue
  p=[365.256*(L/q)**.75/M**.5 for q in bounds(T)]
  plx=float(s['plx']or 0);blend=float(s['contratio']or 0)
  if pri['stellar']=='EPIC' or plx<1.6 or blend>=.5 or p[0]>=35:continue
  if any(k in pri['flags']for k in ('giant','duplicate','luminous')):continue
  h=1.815*R*(p[1]/M)**(1./3.)
  z=1.e6/(109.076*R)**2/math.hypot(75.,105.*10**(.243*(r.mag-12.)))*math.sqrt(h/.49*68/p[1])*len(r.train)**.5
  if z<2.50 and len(r.train)<2: continue
  if e in close or pri['flags']:
   exclusions.append(dict(epic=e,reason='across-split or close pair'if e in close else pri['flags']));continue
  out.append(dict(epic=e,tid=r.tid,Gaia=s['GAIA'],train=' '.join(map(str,r.train)),test=' '.join(map(str,r.test)),r=R,mass=M,t=T,lum=L,source=pri['stellar'],prv=p[0],prg=p[1],pmg=p[2],pem=p[3],dur_h=h,snr1=z,parallax=plx,blend=blend,mag=r.mag,ra=r.ra,dec=r.dec))
 out.sort(key=lambda r:(-r['snr1']*(1.+.6*(' 'in r['train'])),r['epic']))
 assert len({r['Gaia']for r in out})==len(out)==len({r['tid']for r in out})
 return out,exclusions

def prepare():
 rows,exclusions=selection(); files={'sample.csv':csv_bytes(rows),'exclusions.csv':csv_bytes(exclusions)}
 p=OUT/'split.json'; old=json.loads(p.read_bytes())if p.exists()else {}
 m=dict(utc=old.get('utc',stamp()),parent=LOCK,files={k:sha(b)for k,b in files.items()},metadata={str(f):sha(f.read_bytes())for f in FILES},
        n=len(rows),n_excluded=len(exclusions),n_train=sum(len(r['train'].split())for r in rows),
        policy='The full search is exploratory. Only designated primary discovery visits may be used. Some FCOR visits have already been inspected at preselected K2SFF clocks. Previous tests are ineligible. Holdouts require explicit, separately timestamped forecasts. No outside photometry.',
        controls='Replay the 12 original EVEREST discovery host controls at identical settings. Use the same period and morphology tests for both signs.')
 files['split.json']=(json.dumps(m,indent=2)+'\n').encode()
 if p.exists():
  for k,b in files.items():assert (OUT/k).read_bytes()==b,k
 else:
  for k,b in files.items():write(OUT/k,b)
 print(sha(files['split.json']),m['n'],m['n_train'],m['n_excluded'],Counter(x['train']for x in rows),Counter(x['reason']for x in exclusions))
 print('small stars',sum(r['r']<.35 for r in rows),'z(1.6)>=8',sum(r['snr1']*1.6**2>=8 for r in rows))
if __name__=='__main__':prepare()
