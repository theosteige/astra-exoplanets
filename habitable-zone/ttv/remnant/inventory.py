"""Static host census of unspent whole-quarter splits. No observation access or product headers."""
from pathlib import Path
import sys,math,json,gzip,csv,hashlib,collections,io
import numpy as np
from scipy.special import ndtr
D=Path(__file__).resolve().parent;T=D.parent;S=T.parent;P=S/'astra-exoplanets/habitable-zone'
from assignment import assigned,read
def output(name,seq):
 stream=io.StringIO();tab=csv.DictWriter(stream,list(seq[0]));tab.writeheader();tab.writerows(seq)
 raw=stream.getvalue().encode()
 if name.endswith('.gz'):raw=gzip.compress(raw,mtime=0)
 (D/name).write_bytes(raw)
def sky(x):
 return np.array([(float(t['ra']),float(t['dec']))for t in x])
def separation(t,u):
 return 3600.*np.sqrt(((u[:,0]-float(t['ra']))*np.cos(np.deg2rad(float(t['dec']))))**2+(u[:,1]-float(t['dec']))**2)
def setup():
 reject=assigned()
 for key in ['relay/roster.csv','relay/proposal.csv','sample.csv','singles/roster.csv','frontier/roster.csv','bonus/roster.csv','side/roster.csv','short/metadata.csv','resolved/metadata.csv','eclipse/guard.csv','gap/metadata.csv','gap/proposal.csv','opal/metadata.csv','elongated/metadata.csv']:
  for v in read(T/key):
   reject.update(str(v[z])for z in ('KIC','peer','donor')if str(v.get(z,'')))
   reject.update(str(v.get('peers','')).split())
 reject.update('4472818 5514383 7517261 7747457 7908367'.split())
 old_files=['resonance/metadata.csv','interior/metadata.csv','companion/triage.csv','wide/triage.csv','wide/menu.csv','binary/menu.csv','binary/triage.csv','relay/proposal.csv']
 flags=collections.defaultdict(list)
 for x in old_files:
  for r in read(T/x):
   if r.get('flags'):flags[r['KIC']].append(x.split('/')[0]+'='+r['flags'])
 rows=read(T/'interior/all_host_metadata.csv.gz')
 old=sky([v for n in 'resonance interior companion wide binary relay'.split()for v in read(T/n/'roster.csv')])
 imaging=[v for v in (T/'interior/static/furlan2.tsv').read_text().splitlines()if v.strip()and not v.startswith('#')]
 obs={v['KIC'].strip():v for v in csv.DictReader([imaging[0]]+imaging[3:],delimiter='\t')}
 cats=collections.defaultdict(list);dr25=collections.defaultdict(list)
 for p in read(T/'interior/static/KeplerARCH_20231117.csv'):
  if p['Period']and p['Disposition'].startswith('P'):cats[p['KIC']].append(p)
 for r in read(S/'refs/kepler/koi.csv.gz'):
  if r['koi_disposition']!='FALSE POSITIVE':dr25[r['kepid']].append(r)
 out=[]
 for r in rows:
  k=r['KIC']
  if r["excluded"]=="True"or k in reject or k in ['3426367','10990886']or float(r['nearest'])<=125.5 or (float(r['blocked'])<=125.5 and k!=r['blocker']):continue
  sep=min(separation(r,old))
  if sep<126. or int(r['testq'])<3 or int(r['trainq'])<8 or float(r['prv'])>197. or float(r['RUWE'])>1.37:continue
  c=[v.copy()for v in cats[k]];a=dr25[k];confirmed=sum(v['koi_disposition']=='CONFIRMED'for v in a)
  if not c or any(float(t["Period"])<=0. for t in c):continue # ambiguous negative-period single-event placeholders
  for h in a:
   if h["koi_period"] and all(abs(float(h["koi_period"])/float(v["Period"])-1.)>.001 for v in c):
    c.append(dict(Period=h["koi_period"],tdur=h["koi_duration"],radius=h["koi_prad"],Disposition="DR25",SNR=0.))
  anchors=sorted((float(v['Period']),float(v['tdur']or 4.),float(v['radius']or 5.),v['Disposition'],float(v['SNR']or 0.))for v in c)
  im=obs.get(k,{})
  metadata=dict(KIC=k,name=r['kepler_name']or r['kepoi_name'],record=r['survey'],ra=r['ra'],dec=r['dec'],R=float(r['Rad']),M=float(r['Mass']),T=float(r['Teff']),Pmin=float(r['prv']),Pmax=float(r['pem']),kp=float(r['kepmag']),ruwe=float(r['RUWE']),n=int(r['nq']),nconf=confirmed,nanchor=len(anchors),periods=' '.join(str(v[0])for v in anchors),radii=' '.join(str(v[2])for v in anchors),nbr=im.get('Nc','').strip(),imaged=im.get('Tel','').strip(),prior_flags=' | '.join(sorted(set(flags[k]))),d_program=sep,nearest=float(r['nearest']),previous=r['blocked'],blocker=r['blocker'],D=r['train'],H=r['test'])
  out.append((metadata,r,anchors))
 return out
CAL={int(v['q']):(float(v['start'])+.62,float(v['end'])-.62)for v in read(T/'relay/calendar.csv')}
def sample(m,r,known,N=4096):
 qd=list(map(int,m['D'].split()));qt=list(map(int,m['H'].split()))
 assert not set(qd)&set(qt)and len(qd)+len(qt)==m['n']
 a=np.asarray([CAL[j]for j in qd+qt]);span=np.diff(a,axis=1).sum()
 rng=np.random.default_rng(int(m['KIC'])+23879)
 mask=min(.72,sum(2.8*max(1.,h)/(24.*p)for p,h,rad,f,s in known))
 live=np.clip(float(r['dutycycle'])*float(r['dataspan'])/span,.05,.965)*.95*(1.-mask)
 p=m['Pmin']*(m['Pmax']/m['Pmin'])**rng.random(N)
 eccentricity=np.minimum(.36,np.abs(rng.normal(size=N))*(.05 if m['nanchor']>=2 else .13))
 es=eccentricity*np.sin(2.*np.pi*rng.random(N))
 valid=(p/m['Pmin']>(1.-eccentricity**2)**(-.375))
 near=np.zeros(N,dtype=bool)
 for per,h,rad,flag,s in known:
  ratio=np.maximum(p/per,per/p)
  valid&=(ratio>(1.57 if rad>=7. else 1.23))&(ratio**(2./3.)*np.where(p>per,1.-eccentricity,1./(1.+eccentricity))>1.11)
  for frac in [1.33333333,1.5,1.66666667,2.]:near|=abs(np.log(ratio/frac))<.028
 ph=rng.random((N,1));events=np.diff(np.floor(a[None,:,:]/p[:,None,None]+ph[:,:,None]),axis=-1)[:,:,0].astype(int)
 take=rng.binomial(np.maximum(0,events),live);disc=take[:,:len(qd)];test=take[:,len(qd):]
 nd=disc.sum(1);nh=test.sum(1);nq=(test>0).sum(1)
 base=valid&(nd>=4)&((disc>0).sum(1)>=3)&(nh>=2)&(nq>=2)
 b=rng.uniform(0.,.90,N)
 duration=1.816*m['R']*(p/m['M'])**(1./3.)*np.sqrt(1.-b**2)*np.sqrt(1.-eccentricity**2)/(1.+es)
 noise=np.exp(np.interp(np.log(duration),np.log(np.array([1.5,3.,6.,12.])),np.log([float(r['rrmscdpp'+s])for s in ['01p5','03p0','06p0','12p0']])))
 def energy(radius,eff):
  depth=1.e6*(radius/(109.076*m['R']))**2*.89
  score=eff*depth/noise
  z=ndtr(score*np.sqrt(nd)-7.1)*ndtr(score*np.sqrt(nh)-5.)*base
  return z,score*np.sqrt(nh)
 theta=.00465047*m['R']/(m['M']*(max(v[0]for v in known)/365.256)**2)**(1./3.)
 rho=.00465047*m['R']/(m['M']*(p/365.256)**2)**(1./3.)*(1.+es)/(1.-eccentricity**2)
 def align(width):
  sig=np.deg2rad(width)
  def primitive(x):return x*ndtr(x)+np.exp(-.5*x*x)/np.sqrt(2.*np.pi)
  return np.clip((primitive((rho+theta)/sig)-primitive((rho-theta)/sig))*sig/theta-1.,0.,1.)
 pgeo=align(1.9 if m['nanchor']>=2 else 5.);broad=align(6.5);iso=np.clip(rho,0.,1.)
 factors=[(.075,1.3),(.075,1.6),(.07,2.3)]
 info=dict(mask=mask,live=float(live),joint=float(base.mean()),cover3=float((base&(nh>=3)).mean()))
 sim=0.;dim=np.zeros(N)
 for occ,rad in factors:
  z,zt=energy(rad,.76);z_lo,_=energy(rad,.55);u=str(round(10*rad))
  info['coverage'+u]=float(np.mean(z));info['geo'+u]=float(np.mean(z*pgeo));info['z'+u]=float(np.median(zt))
  dim+=occ*z;sim+=occ*np.mean(z_lo*pgeo)
 info.update(rocky=.075*(info['geo13']+info['geo16']),all=float(np.mean(dim*pgeo)),many=float(np.mean(dim*pgeo*(nh>=3))),inside=float(np.mean(dim*pgeo*(p<known[-1][0]))),resonant=float(np.mean(dim*pgeo*near)),broad=float(np.mean(dim*broad)),isotropic=float(np.mean(dim*iso)),low=sim)
 return info
def main():
 ledger=setup();z=[]
 for m,r,a in ledger:
  info=sample(m,r,a);z.append(dict(**m,**info))
 z.sort(key=lambda r:-(r['all']+r['rocky']+.25*r['low']))
 output('opportunities.csv.gz',z)
 print('metadata',len(z),'joint > .1',sum(v['joint']>.1 for v in z),'records with geo > .001',sum(v['all']>.001 for v in z))
 for v in z[:20]:
  print(v['KIC'],v['name'],round(v['Pmin'],1),v['nconf'],v['imaged'],v['nbr'],*[round(v[key],5)for key in ['all','rocky','many','low']],v['prior_flags'][:70])
if __name__=='__main__':main()
