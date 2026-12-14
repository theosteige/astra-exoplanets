"""Select repeated K2 hosts with known transit clocks or imaging metadata."""
import csv,io,math,json,sys
from pathlib import Path
from collections import Counter,defaultdict
from acquire import D,LOCK,sample,sha,stamp,write,session
from rank_k2 import stellar,priors,bounds
from continuation_plan import csv_bytes
ROOT=D/'optics'
URL='https://exofop.ipac.caltech.edu/tess/json/imaging.csv'
COLUMNS=['TIC ID','Telescope','Instrument','Filter','Image Type']
def pin(path,b):
 if path.is_file():
  if path.read_bytes()!=b:raise ValueError('different input '+str(path))
 else:write(path,b)
def extract(data,frozen=None):
 ids={s.tid for s in sample().values()if s.tid}
 a=list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))));h=sha(data)
 selected=[{k:v[k]for k in COLUMNS}for v in a if v['TIC ID']in ids]
 report=dict(url=URL,sha256=h,size=len(data),rows=len(a),tics=len({v['TIC ID']for v in a}),selected=len(selected),columns=COLUMNS)
 if frozen is None:
  pin(ROOT/'imaging.csv',csv_bytes(selected));pin(ROOT/'source.json',(json.dumps(report,indent=2)+'\n').encode())
 else:assert frozen==report and csv_bytes(selected)==(ROOT/'imaging.csv').read_bytes()
def known():
 catalog=defaultdict(list)
 for x in csv.DictReader((D/'history.csv').open()):
  if x['default_flag']=='1' and x['pl_orbper']:catalog[int(x['epic'])].append(x)
 return catalog

def choose():
 metadata=defaultdict(set)
 for row in csv.DictReader((ROOT/'imaging.csv').open()):
  if row['Image Type'].strip().lower() in ('speckle','ao','adaptive optics','lucky imaging','lucky'):
   metadata[row['TIC ID']].add(row['Instrument'].strip())
 catalog=known();st=stellar();out=[];reject=[]
 counts=Counter(r.tid for r in sample().values())
 for e,r in sample().items():
  instruments='|'.join(sorted(metadata[r.tid]))
  if not r.control and not (r.test and (instruments or catalog[e])):continue
  p=priors(r,st.get(e));R,M,T,L=p['radius'],p['m'],p['teff'],p['L']
  name='control' if r.control else 'prior' if catalog[e]else 'imaging'
  if r.control:R,M,T,L=r.r,r.mass,r.t,r.lum
  rec=dict(epic=e,tid=r.tid,kind=name,train=' '.join(map(str,r.train)),test=' '.join(map(str,r.test)),instruments=instruments,clocks=len(catalog[e]),flags=p['flags'])
  why=''
  if not r.control:
   if counts[r.tid]>1 or 'duplicate'in p['flags']:why='duplicate or split TIC'
   elif catalog[e] and all(x['disposition']=='FALSE POSITIVE' for x in catalog[e]):why='only catalogued false positives'
   elif e==211817229:why='published secondary eclipse'
   elif e==211428897:why='published 1.1 arcsec visual binary'
   elif all(x['pl_rade']and float(x['pl_rade'])>8. for x in catalog[e])and catalog[e]:why='only oversized companions'
   elif not (.075<R<.85 and .07<M<.97 and 2400<T<4900 and L>0.):why='stellar screen'
  if not why:
   ps=[365.256*(L/q)**.75/M**.5 for q in bounds(T)]
   if not r.control and ps[0]>(130 if len(r.train)>1 else 70):why='period screen'
  if why:reject.append(dict(**rec,reason=why));continue
  h=1.815*R*(ps[1]/M)**(1./3.)
  out.append(dict(**rec,r=R,mass=M,t=T,lum=L,prv=ps[0],prg=ps[1],pmg=ps[2],pem=ps[3],dur_h=h))
 return out,reject

def plan():
 out,reject=choose()
 pin(ROOT/'sample.csv',csv_bytes(out));pin(ROOT/'excluded.csv',csv_bytes(reject))
 dest=ROOT/'split.json'
 utc=json.loads(dest.read_bytes())['utc'] if dest.exists()else stamp()
 files={k:sha((ROOT/k).read_bytes())for k in ['imaging.csv','source.json','sample.csv','excluded.csv']}
 record=dict(utc=utc,parent=LOCK,metadata=files,n=len(out),visits=sum(len(r['train'].split())for r in out),
  design='Use only the original K2 discovery visits. The controls have previously opened test visits which cannot support another independent test. Never open any test visits here. Imaging availability follows public metadata. No images, contrasts or external time series used. Existing known-host discovery products may have been analysed previously. Fit known transits within each discovery visit. Search both signs after removal, with masking and no removal as stress tests. A new signal must be forecast and sealed separately before opening any held-out visit.')
 pin(dest,(json.dumps(record,indent=2)+'\n').encode())
 print(sha(dest.read_bytes()),record['visits'],Counter(x['kind']for x in out),Counter(x['reason']for x in reject),flush=True)
if __name__=='__main__':
 if '--catalog'in sys.argv:
  r=session().get(URL,timeout=(10,80));r.raise_for_status()
  extract(r.content,json.loads((ROOT/'source.json').read_bytes())if (ROOT/'source.json').exists()else None)
 plan()
