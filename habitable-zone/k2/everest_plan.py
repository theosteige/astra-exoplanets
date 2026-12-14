"""Select high-sensitivity cool stars from the initial split for EVEREST-only discovery."""
from acquire import *
from rank_k2 import stellar,priors,bounds
import math
OUT=D/'everest'
def table():
 st=stellar();a=sample()
 veto={int(x['epic'])for x in csv.DictReader(open('findings/identifier_hits.csv'))}
 veto.update(int(x[key])for x in csv.DictReader(open('findings/pairs.csv'))for key in ('first_epic','second_epic')if float(x['sep_arcsec'])<24.)
 # Previously tested science stars cannot enter this survey.
 veto.update([211756629,212609826,211840179,211693763,211705744,212563954])
 rows=[]
 for e,r in a.items():
  if not r.control and (e in veto or r.known=='True' or not r.test or 16 in r.train):continue
  f=priors(r,st.get(e));R,M,T,L=f['radius'],f['m'],f['teff'],f['L']
  if not r.control and (f['flags']or f['stellar']=='EPIC'or not(.075<=R<.55 and .075<=M<.60 and 2440<T<4100)):continue
  p=[365.256*(L/x)**.75/M**.5 for x in bounds(T)]
  if not r.control and (p[0]>47. or (p[0]>31. and len(r.train)==1)):continue
  h=1.815*R*(p[1]/M)**(1./3.)
  z=1.e6/(109.076*R)**2/math.hypot(75.,105.*10**(.243*(r.mag-12.)))*math.sqrt(h/.49*68*len(r.train)/p[1])
  if not r.control and (z<3.2 or (z<4.7 and len(r.train)==1)):continue
  rows.append(dict(epic=e,tid=r.tid,train=' '.join(map(str,r.train)),test=' '.join(map(str,r.test)),control=r.control,r=R,mass=M,t=T,lum=L,source=f['stellar'],prv=p[0],prg=p[1],pmg=p[2],pem=p[3],dur_h=h,snr1=z,score=math.log(z)+.6*(len(r.train)>1)+100*bool(r.control)))
 return sorted(rows,key=lambda q:(-q['score'],q['epic']))[:1130]
def prepare():
 rows=table();z=io.StringIO();w=csv.DictWriter(z,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 b=z.getvalue().encode();f=OUT/'sample.csv';m=OUT/'split.json'
 if m.exists():assert f.read_bytes()==b and sha(b)==json.loads(m.read_bytes())['sample']
 else:
  write(f,b)
  lock=dict(utc=stamp(),sample=sha(b),parent=LOCK,subsample='Highest expected transit signal-to-noise cool stars and original controls. EVEREST FCOR discovery products only. No reserve use or access under this assignment.',n=len(rows))
  write(m,(json.dumps(lock,indent=2)+'\n').encode())
 print(sha(m.read_bytes()),'stars',len(rows),'products',sum(len(v['train'].split())for v in rows),'controls',sum(bool(a['control'])for a in rows))
if __name__=='__main__':prepare()
