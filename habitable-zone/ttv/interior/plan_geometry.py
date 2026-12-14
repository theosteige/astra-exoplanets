"""Catalog-only scheduling for planets inside, between and exterior to transiting anchors."""
from resonant import *
from identity import read,digest
from geometry_prior import catalog,START,END,SPAN
from scipy.special import ndtr
from math import pi
def projected(q,anchors,covered,N=4096):
 tr=np.array(list(map(int,q.train.split())))-1;te=np.array(list(map(int,q.test.split())))-1
 assert len(set(np.r_[tr,te]))==len(tr)+len(te)==q.nq
 rng=np.random.default_rng(int(q.KIC)+200456)
 ph=rng.random(N);p=q.prv*np.exp(rng.random(N)*np.log(q.pem/q.prv))
 ecc=np.minimum(.40,abs(rng.normal(size=N))*(.055 if len(anchors)>=2 else .12))
 es=ecc*np.sin(rng.uniform(0.,2*pi,N))
 within=(p<q.dataspan*.409)&(p/q.prv>=(1.-ecc**2)**(-.375))
 nearest=np.full(N,1e3);near=np.zeros(N,dtype=bool)
 for a in anchors:
  rat=np.maximum(p/a,a/p);nearest=np.minimum(rat,nearest)
  within&=(rat>=1.22)&((rat**(2./3.)*np.where(p>a,1.-ecc,1./(1.+ecc)))>1.1)
  for j in [1.25,4./3.,1.5,2.]:near|=abs(np.log(rat/j))<.026
 interior=p<max(anchors);gap=interior&(p>min(anchors))
 periods=np.asarray(covered.koi_period);hours=np.asarray(covered.koi_duration)
 mask=min(.36,np.nansum(np.maximum(hours,1.)*2.8/(24.*periods)))
 live=np.clip(.95*q.dataspan*q.dutycycle/sum(SPAN[np.r_[tr,te]]),.06,.975)*(1.-mask)
 epoch=(np.floor(END[None,:]/p[:,None]+ph[:,None])-np.floor(START[None,:]/p[:,None]+ph[:,None])).astype('i')
 sampled=rng.binomial(epoch,live);a=sampled[:,tr];b=sampled[:,te]
 n=a.sum(axis=1);nt=b.sum(axis=1);nb=(b>0).sum(axis=1)
 # At least three supportable test events in at least two quarters.
 usable=within&(n>=4)&(nt>=3)&((a>0).sum(axis=1)>=3)&(nb>=2)
 # Conservative geometrical model conditioned only on longest accepted transiting anchor.
 b0=.00465047*q.Rad/(q.Mass*(max(anchors)/365.256)**2)**(1./3.)
 bo=.00465047*q.Rad/(q.Mass*(p/365.256)**2)**(1./3.)*(1.+es)/(1.-ecc**2)
 def weight(sig):
  def F(z):return z*ndtr(z)+np.exp(-z*z/2.)/np.sqrt(2.*np.pi)
  sig=np.deg2rad(sig)
  return np.clip((F((bo+b0)/sig)-F((bo-b0)/sig))*sig/b0-1.,0.,1.)
 w=weight(1.7 if len(anchors)>1 else 5.5);broad=weight(3.2 if len(anchors)>1 else 10.)
 impact=rng.uniform(.02,.95,N)
 dur=1.815*q.Rad*(p/q.Mass)**(1./3.)*np.sqrt(1.-impact**2)*np.sqrt(1.-ecc**2)/(1.+es)
 cdpp=np.exp(np.interp(np.log(dur),np.log([1.5,3.,6.,12.]),np.log([q.rrmscdpp01p5,q.rrmscdpp03p0,q.rrmscdpp06p0,q.rrmscdpp12p0])))
 trials=[]
 for r in [1.3,1.6,2.3]:
  z0=.72e6*(.0091577*r/q.Rad)**2/cdpp
  p0=ndtr(z0*np.sqrt(n)-7.3)*ndtr(z0*np.sqrt(nt)-4.65)
  p1=ndtr(z0*np.sqrt(np.maximum(nt-1.,0.))-2.2)**2
  trials.append(usable*p0*p1)
 ids='13 16 23'.split();f={}
 for k,u in zip(ids,trials):
  for key,mask in [('geo',w),('near',w*near),('inner',w*interior),('gap',w*gap),('broad',broad),('iso',bo),('q3',w*(nb>=3))]:f[key+k]=float(np.mean(u*mask))
 f.update(sched=np.mean(usable),inband=np.mean(within),mean_ptransit=np.mean(w),res=np.mean(near&within),inside=np.mean(usable&interior),gap=np.mean(usable&gap),p3q=np.mean(usable&(nb>=3)))
 for title,key in [('rank','geo'),('nrank','near'),('drank','broad'),('irank','iso'),('inside_rank','inner'),('gap_rank','gap'),('q3_rank','q3')]:
  f[title]=sum(f[key+r]*o for r,o in zip(ids,[.075,.075,.07]))
 return f
def run():
 x=selected()
 x.to_csv(D/'all_host_metadata.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 x=x[(x.blocked>180.)&(x.nearest>125.)&(x.RUWE<1.30)&(x.trainq>=8)&(x.testq>=2)&(x.prv<242.)]
 ps,koi,orders=catalog(x);arch=pd.read_csv(D/'static/KeplerARCH_20231117.csv',low_memory=False)
 seen={int(z['KIC']):z for z in read(D/'static/furlan2.tsv')}
 acc=arch[(arch.Disposition.str[0]=='P')&(arch.Period>.2)&(arch.Period<1450)&(arch.radius>0)&(arch.radius<6.5)&(arch.SNR>=8.)]
 out=[]
 for y in x.itertuples():
  k=y.KIC
  if k not in koi or not np.isfinite(y.known_max)or y.known_max>=7.:continue
  ko=koi[k];a=acc[acc.KIC==k];others=ps[k]
  if not len(a):continue
  # Require period agreement between the cumulative and 2024 accepted clocks.
  anchors=sorted(set(v for v in ko.koi_period if any(abs(a.Period/v-1.)<.001)))
  if not anchors or len(anchors)!=len(ko)or len(a)!=len(ko):continue
  if any(not any(abs(z/r-1.)<.001 for r in anchors)for z in others.pl_orbper.dropna()):continue
  if any(a.SNR<10.)and not len(others):continue
  if any(a.radius>5.)and len(a)==1:continue
  g=y._asdict();g.pop('Index',None)
  g.update(projected(y,anchors,orders[k]))
  f=seen.get(k,{});imaged=int(bool(f));ncomp=int(f.get('Nc','')or 0)if imaged else -1
  g.update(cached=(T.parent/(y.survey+'_cache')/(str(k)+'.npz')).is_file(),n_ps=len(others),n_confirm=int(sum(ko.koi_disposition=='CONFIRMED')),imaged=imaged,imaging_comp=ncomp,instruments=f.get('Tel',''),arch_min=min(a.SNR),anchors=' '.join(map(str,anchors)))
  # Only an approximate prioritization, never a discovery probability.
  weight=(1.+.40*(len(anchors)>1)+.22*bool(g['n_confirm']))*(1.+.35*(ncomp==0)-.60*(ncomp>0))
  g['priority']=weight*(g['rank']+.37*g['nrank']+.95*g['inside_rank']+.6*g['gap_rank']+.5*g['q3_rank'])
  out.append(g)
 s=pd.DataFrame(out).sort_values('priority',ascending=False);s=s[(s['rank']>0.)&s['rank'].notna()]
 s.to_csv(D/'static_all.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 top=s[s.imaging_comp<=0].nlargest(100,'priority')
 for label,v in [('all',s),('interior',s[s.inside>0]),('first60',top.head(60)),('first100',top),('multi',s[s.multiplicity>1])]:
  print(label,'n',len(v),'multi',sum(v.multiplicity>1),'AO',sum(v.imaged),'expected if completeness unrestricted',np.round(v[['rank','drank','irank','nrank','inside_rank','gap_rank','q3_rank']].sum().values,5))
 print(s[s.inside>0][['KIC','kepler_name','koi_period','prv','inside','imaged','imaging_comp','rank','inside_rank']].round(5).to_string(index=False))
 print(top[['KIC','kepler_name','koi_period','prv','sched','imaged','imaging_comp','rank','priority']].head(12).round(5).to_string(index=False))
if __name__=='__main__':run()
