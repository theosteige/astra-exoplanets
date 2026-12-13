"""Triage signed sequences with independent catalogue stellar parameters."""
from shortlist import *
from collections import Counter
def stellar():
 p=D/'stellar.csv'
 if p.exists():
  if sha(p.read_bytes())!=json.loads((D/'stellar_context.json').read_text())['files']['stellar.csv']:raise RuntimeError('stellar metadata changed')
 else:p=Path('tmp/stellar.csv')
 return {int(x['epic']):x for x in csv.DictReader(p.open())}
def bounds(t):
 T=t-5780.
 coeffs=[[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15],[1.107,1.332e-4,1.58e-8,-8.308e-12,-1.931e-15],[.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16],[.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]]
 return [sum(w*T**j for j,w in enumerate(c))for c in coeffs]
def priors(r,a):
 if not a:return dict(radius=r.r,m=r.mass,teff=r.t,L=r.lum,stellar=r.origin,flags='no TIC')
 flags=[]
 if a['TWOMASS']and a['TWOMASS']not in r.tm_name:flags.append('2MASS')
 if float(a['contratio']or 0)>.5:flags.append('contamination')
 if a['disposition']or a['duplicate_id']:flags.append('duplicate')
 if a['lumclass']and a['lumclass']!='DWARF':flags.append('giant')
 if a['Teff']and a['rad']and a['mass']and float(a['mass'])>0 and float(a['rad'])>0:
  R,M,T=float(a['rad']),float(a['mass']),float(a['Teff'])
  return dict(radius=R,m=M,teff=T,L=float(a['lum']or R**2*(T/5772.)**4),stellar='TIC',flags=' '.join(flags))
 if a['Kmag']and a['plx']and float(a['plx'])>0 and float(a['e_plx']or 100)<.12*float(a['plx']):
  MK=float(a['Kmag'])+5*math.log10(float(a['plx']))-10
  if 4.5<MK<10:
   # Rough Mann+15 radius and Mann+19 mass; no reddening correction for this triage.
   R=1.9515-.3520*MK+.01680*MK**2
   M=10**sum(c*(MK-7.5)**i for i,c in enumerate([-.642,-.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4]))
   T=float(a['Teff']or r.t)
   return dict(radius=R,m=M,teff=T,L=R**2*(T/5772.)**4,stellar='triage_MK',flags=' '.join(flags))
  if MK<4.5:flags.append('luminous')
 return dict(radius=r.r,m=r.mass,teff=r.t,L=r.lum,stellar=r.origin,flags=' '.join(flags))
def rows(r,data,a,k):
 pri=priors(r,a);R=pri['radius'];M=pri['m'];L=pri['L'];T=pri['teff']
 if not 0<R<.90 or not 0<M<1.05 or not 2350<T<5000 or not L>0:return []
 rv,rg,mg,em=bounds(T)
 out=[];hits=data['hits'];rot=[u for m in data['visits']for u in m['rot']]
 for v in hits:
  P=v['period'];duration=v['duration'];sg=v['sign'];f=L/((P/365.256)**(4/3)*M**(2/3));rp=R*109.076*math.sqrt(v['depth']*1e-6);dr=duration*24/(1.815*R*(P/M)**(1/3))
  if not .18<rp<3.05 or not em*.74<f<rv*1.35 or not .32<dr<1.55:continue
  opp=max([u['rank_score']for u in hits if u['sign']==-sg and (u['nev']>2)==(v['nev']>2)]+[0.])
  positive=max([u['rank_score']for u in hits if u['sign']==sg and (u['nev']>2)==(v['nev']>2)]+[0.])
  dist=min([abs(math.remainder(P/p,1))/(duration/p)for p,amp in rot if amp>.35]+[99.])
  known=[x['pl_name']for x in k if x['pl_orbper'] and (abs(P/float(x['pl_orbper'])-1.)<.003 or abs(math.remainder(P/float(x['pl_orbper']),1.))*float(x['pl_orbper'])<duration*.25)]
  if known:continue
  score=v['rank_score']-.27*max(0.,opp-5.5)-.20*max(0.,positive-v['rank_score']-1.5)-.5*(v['nev']==2)-.6*(dist<.8)-.5*(v['nc']<len(data['visits']))-.5*(f<em or f>rv)-.4*(rp>2.55)-.6*(dr<.50 or dr>1.28)-.55*bool(pri['flags'])-.15*(pri['stellar']=='EPIC')
  out.append(dict(epic=r.epic,tid=r.tid,**pri,mag=r.mag,test=r.test[0],prior=r.known,dist=dist,opp=opp,score=score,estimate_rp=rp,estimate_dr=dr,estimate_s=f,em=em,rv=rv,hz=('conservative'if mg<f<rg else 'optimistic' if em<f<rv else 'margin'),**v))
 return out
def rank(out='tmp/filtered.csv'):
 table=sample();st=stellar();prev=known();nr=0;vis=0;pool=[];cohort=Counter()
 for r in table.values():
  if r.control:continue
  d=load(r)
  if not d:continue
  nr+=1;vis+=len(d['visits'])
  hits=rows(r,d,st.get(r.epic),prev.get(r.epic,[]));cohort[bool(hits)]+=1
  pool.extend([x for x in hits if x['score']>=4.6 and x['drop']>2.55])
 print('science stars',nr,'discovery campaigns',vis,'plausible',cohort[True],len(pool),'total retained',flush=True)
 if not pool:return
 pool.sort(key=lambda z:-z['score'])
 with Path(out).open('w')as f:
  wr=csv.DictWriter(f,pool[0],lineterminator='\n');wr.writeheader();wr.writerows(pool)
 fields='epic tid sign period nev mes drop opp nc estimate_dr estimate_rp estimate_s score stellar hz'.split()
 print(' '.join(fields))
 for sg in [1,-1]:
  seen=set()
  for v in pool:
   if v['sign']!=sg or v['epic']in seen:continue
   seen.add(v['epic'])
   print(*[round(v[key],3)if isinstance(v[key],float)else v[key] for key in fields])
   if len(seen)>=(15 if sg>0 else 5):break
if __name__=='__main__':rank(*sys.argv[1:])
