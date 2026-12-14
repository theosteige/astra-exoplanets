"""Approximate orientation and cadence-dependent HZ yield. No measured event times or photometry."""
from resonant import *
from scipy.special import ndtr
import math
RATIOS=np.array([4/3,1.5,5/3,2,2.5,3])
FULL=pd.read_csv(E/'calendar.csv')
START=FULL.start.to_numpy()+.7
END=FULL.end.to_numpy()-.7
SPAN=END-START
def catalog(x):
 ps=pd.read_csv(R/'ps.csv.gz').dropna(subset=['ra','dec'])
 lookup=cKDTree(xyz(ps.ra,ps.dec))
 hits=lookup.query_ball_point(xyz(x.ra,x.dec),r=4.0/206264.806)
 out={k:ps.iloc[rows]for k,rows in zip(x.KIC,hits)}
 koi=pd.read_csv(R/'koi.csv.gz')
 kk=koi[koi.kepid.isin(x.KIC)&(koi.koi_disposition!='FALSE POSITIVE')&(koi.koi_period>0.)]
 good=kk[(kk.koi_duration>0)&(kk.koi_depth>0)&(kk.koi_prad>0)&(kk.koi_model_snr>6.5)]
 return out,{k:v.sort_values('koi_period')for k,v in good.groupby('kepid')},{k:v for k,v in koi[koi.kepid.isin(x.KIC)].groupby('kepid')}
def proj(q,source,known,covered,N=4096):
 # Independent masks sampled from the same calendar distribution. Avoid all original test exposures.
 v=known.iloc[-1];host=float(v.koi_period)
 others=sorted(set(float(i)for i in source.pl_orbper.dropna()if i>0.)|set(float(i)for i in known.koi_period))
 if abs(q.koi_period/host-1.)>.001:return None
 if max(others)>host*1.0004:return None
 tr=np.array(list(map(int,q.train.split())))-1;te=np.array(list(map(int,q.test.split())))-1;allq=np.r_[tr,te]
 assert len(set(allq))==len(allq)==q.nq
 rng=np.random.default_rng(int(q.KIC)+92834)
 ph=rng.random(N);p=q.prv*np.exp(rng.random(N)*np.log(q.pem/q.prv))
 # Keep mean flux inside the optimistic HZ. Eccentricity cannot move hot circular orbits into it.
 ecc=np.minimum(.40,abs(rng.normal(size=N))*(.065 if len(known)>=2 else .14));es=ecc*np.sin(rng.uniform(0.,2*np.pi,N))
 within=(p>=host*1.27)&(p<q.dataspan*.42)&(p/q.prv>=(1.-ecc**2)**(-.375))&((1.-ecc)*(p/host)**(2./3.)>1.09)
 near=np.min(abs(np.log((p/host)[:,None]/RATIOS)),axis=1)<.035
 rp=np.array(covered.koi_duration)/24.;rr=np.array(covered.koi_period)
 mask=min(.36,np.nansum(np.maximum(rp,1./24.)*2.8/rr))
 live=np.clip(.95*q.dataspan*q.dutycycle/sum(SPAN[allq]),.06,.98)*(1.-mask)
 epoch=(np.floor(END[None,:]/p[:,None]+ph[:,None])-np.floor(START[None,:]/p[:,None]+ph[:,None])).astype('i')
 sampled=rng.binomial(epoch,live);a=sampled[:,tr];b=sampled[:,te]
 n=a.sum(axis=1);nt=b.sum(axis=1)
 usable=within&(n>=3)&(nt>=2)&((a>0).sum(axis=1)>=2)&((b>0).sum(axis=1)>=2)
 # Conditional outer transit probability integrated over uniform inner impact parameter.
 b0=.00465047*q.Rad/(q.Mass*(host/365.256)**2)**(1./3.)
 bo=.00465047*q.Rad/(q.Mass*(p/365.256)**2)**(1./3.)*(1.+es)/(1.-ecc**2)
 def weight(sig):
  # 1D mutual tilt approximation marginalized over a transiting anchor
  def F(z):return z*ndtr(z)+np.exp(-z*z/2.)/np.sqrt(2.*np.pi)
  sig=np.deg2rad(sig)
  return np.clip((F((bo+b0)/sig)-F((bo-b0)/sig))*sig/b0-1.,0.,1.)
 w=weight(1.7 if len(known)>1 else 5.5);broad=weight(3.2 if len(known)>1 else 10.)
 impact=rng.uniform(.02,.95,N);dur=(p/q.minP)**(1./3.)*np.sqrt(1.-impact**2)/.85*np.sqrt(1.-ecc**2)/(1.+es)
 rho=dur**.38
 trials=[]
 for r in [1.3,1.6,2.3]:
  z0=.82*q.sn1*r*r*rho
  p0=ndtr(z0*np.sqrt(n)-7.4)*ndtr(z0*np.sqrt(nt)-4.6)
  p1=np.minimum(1.,np.maximum(0.,ndtr(z0*np.sqrt(np.maximum(nt-1.,0.))-1.8))**2)
  trials.append(usable*p0*p1)
 ids='13 16 23'.split();f={}
 for k,u in zip(ids,trials):
  f['geo'+k]=float(np.mean(u*w));f['near'+k]=float(np.mean(u*w*near));f['broad'+k]=float(np.mean(u*broad));f['iso'+k]=float(np.mean(u*bo))
 f['sched']=np.mean(usable);f['inband']=np.mean(within);f['mean_ptransit']=np.mean(w)
 f['res']=np.mean(near&within)
 f['rank']=sum(f['geo'+r]*o for r,o in zip(ids,[.075,.075,.07]))
 f['nrank']=sum(f['near'+r]*o for r,o in zip(ids,[.075,.075,.07]))
 f['drank']=sum(f['broad'+r]*o for r,o in zip(ids,[.075,.075,.07]))
 f['irank']=sum(f['iso'+r]*o for r,o in zip(ids,[.075,.075,.07]))
 return f
def run():
 x=selected();guard={int(d.name)for tag in ['temper','kepler']for d in (T.parent/(tag+'_reserved')).iterdir()if d.is_dir()and d.name.isdigit()};assert not guard&set(x.KIC)
 x=x[x.valid].copy();ps,koi,orders=catalog(x)
 out=[]
 for y in x.itertuples():
  if y.KIC not in koi:continue
  test=proj(y,ps[y.KIC],koi[y.KIC],orders[y.KIC])
  if test is None:continue
  g=y._asdict();g.pop('Index',None)
  g.update(test)
  g.update(cached=(T.parent/(y.survey+'_cache')/(str(y.KIC)+'.npz')).is_file(),n_ps=len(ps[y.KIC]),n_confirm=int(sum(koi[y.KIC].koi_disposition=='CONFIRMED')))
  out.append(g)
 all=pd.DataFrame(out).sort_values('rank',ascending=False)
 all['priority']=all['rank']+1.5*all.nrank
 all['potential']=np.where(all['nrank']>=.0005,'near',np.where((all.multiplicity>1)&(all['rank']>.0008),'multi','other'))
 for label,x in [('total',all),('near',all[all.near_res]),('near strong',all[all.potential=='near']),('multi',all[all.potential=='multi']),('top-45',all.nlargest(45,'priority')),('top-80',all.nlargest(80,'priority')),('top-115',all.nlargest(115,'priority'))]:
  sums=[x[f].sum()for f in ['rank','drank','irank','nrank','geo13','geo16','geo23']]
  print(label,len(x),'cached',sum(x.cached),'multiples',sum(x.multiplicity>1),'discovery',x.trainq.sum(),'test',x.testq.sum(),'expected nominal broad isotropic near and conditional',np.round(sums,4))
 print(all.nlargest(20,'priority')['KIC survey kepler_name multiplicity cached Rad kepmag prv koi_period nres sn16 sched geo13 geo16 geo23 rank nrank'.split()].round(4).to_string(index=False))
 cols='KIC survey ra dec kepler_name multiplicity kepoi_name n_confirm n_ps cached known_max koi_period Rad Mass Teff kepmag prv pem sn16 sn24 train test near_res ratio nres inband sched res mean_ptransit geo13 geo16 geo23 near13 near16 near23 rank nrank drank irank priority potential'.split()
 all[cols].to_csv(D/'static_all.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':run()
