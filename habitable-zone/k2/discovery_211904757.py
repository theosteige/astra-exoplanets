"""Repeat the EVEREST C5+C18 detection and test its detector and phase dependence."""
from reset_guard import *
from scipy.special import logsumexp
from scipy.stats import qmc
from joint import evaluate as posterior,diagnostics
from astropy.timeseries import LombScargle
from heldout import predtest
import everest_fetch as eve,pdc

E=211904757
ROOT=Path('findings/secondary')/str(E)
DRAWS=ROOT/'draws.csv'
def sources(e):
 r=eve.roster()[e];assert r.train==(5,18)and r.test==(16,)
 if e!=E:raise ValueError('non-target')
 return dict(FCOR=list(eve.curves(e)),PDC=list(pdc.products(r)),K2SFF=list(raw(r)),SAP=list(pdc.products(r,column='SAP_FLUX')))
def seq(x):
 return [(c,t,y,max(8.,mad(np.diff(y)[np.diff(t)<1.45*CAD])/math.sqrt(2.)))for c,t,y,m in x]
def recover():
 r=eve.roster()[E]
 x=run_one(eve,r)
 trial=next(q['v']for q in x['eval']if q['v']['sign']==1 and abs(q['v']['period']-26.6713673667)<1.e-6)
 assert round((trial['last']-trial['first'])/trial['period'])==43
 return trial
def trials(v,s):
 rows=[];events=[];harm=[];rotn=[];files=[]
 for tag,rawdata in s.items():
  z=seq(rawdata)
  for c,t,y,m in rawdata:
   files.append(dict(source=tag,campaign=c,sha256=m['sha256'],url=m['url'],bytes=m['size']))
   keep=abs(phase(t,v['period'],v['first']))>v['duration']
   ls=LombScargle(t[keep],np.clip(y[keep],-4*mad(y),4*mad(y)))
   f,a=ls.autopower(minimum_frequency=.019,maximum_frequency=12,samples_per_peak=11)
   loc=find_peaks(a)[0]
   for order,j in enumerate(loc[np.argsort(-a[loc])[:5]],1):
    rotn.append(dict(source=tag,camp=c,rank=order,peak_d=1/f[j],power=a[j],trial_over_rotation=v['period']*f[j],p0=ls.power(1./v['period']),p2=ls.power(2./v['period'])))
  for deg,bd,preserve in [(1,4.,False),(1,4.,True),(1,7.,False),(2,2.85,True),(2,5.,False),(2,7.,False)]:
   x=event_windows(z,v,degree=deg,bound=bd,preserve=preserve);a,b=stat2(x,v)
   keys=dict(source=tag,degree=deg,bound=bd,keep_spikes=preserve)
   if a:rows.append(dict(**keys,**a))
   events.extend(dict(**keys,**u)for u in b)
  # Integer-cycle alternatives and shorter-period aliases at the same origin.
  for label in list(range(-3,4))+list(range(5,10)):
   div=label-3 if label>=5 else 1
   p=(v['last']-v['first'])/(43+label) if div==1 else v['period']/div
   alt=dict(v,period=p)
   w=event_windows(z,alt,preserve=False,exclude=(div if div!=1 else 0))
   a,b=stat2(w,alt)
   if a:harm.append(dict(source=tag,cycles=43+label if div==1 else 43*div,divisor=div,period=p,**a))
 for name,t in [('reductions',rows),('events',events),('aliases',harm),('rotation',rotn),('measurements',files)]:save(ROOT/(name+'.csv'),t)
 return rows
def fit(v,z,shrink=False,power=17):
 w=event_windows(z,v,degree=1,bound=4.,preserve=False)
 if shrink:w=[l for l in w if l.j not in (0,1)]
 assert [a.j for a in w]==([2,42,43]if shrink else [0,1,2,42,43])
 d=v['duration'];base=v['first']
 lo=np.array([-.65,-.65,np.log(.60),.04]);hi=np.array([.65,.65,np.log(1.65),.40])
 u=lo+(hi-lo)*qmc.Sobol(4,scramble=True,seed=E).random_base2(power)
 chunks=[posterior(w,d,1,u[i:i+4096])for i in range(0,len(u),4096)]
 ll,mu,sd=[np.concatenate(a)for a in zip(*chunks)]
 wt=np.exp(ll-logsumexp(ll));rng=np.random.default_rng(E+16)
 n=1024;ix=np.searchsorted(wt.cumsum(),(np.arange(n)+rng.random(n))/n)
 p=u[ix];dep=mu[ix]+sd[ix]*rng.standard_normal(n)
 bad=dep<=0.
 while bad.any():
  dep[bad]=mu[ix[bad]]+sd[ix[bad]]*rng.standard_normal(bad.sum());bad=dep<=0.
 vals=np.c_[base+p[:,0]*d,v['period']+(p[:,1]-p[:,0])*d/43.,d*np.exp(p[:,2]),p[:,3],dep]
 mid=np.median(vals,axis=0);qt=[.005,.025,.16,.5,.84,.975,.995]
 summary=dict(parameter_quantiles=np.quantile(vals,qt,axis=0).T.tolist(),probability=qt,ess=float(1./(wt@wt)),
    events=[diagnostics(l,*mid[:4])for l in w],predictions={str(j):np.quantile(vals[:,0]+j*vals[:,1],qt).tolist()for j in [36,37,38]})
 return vals,summary
def channel(v):
 r=pdc.pdc_sample()
 ids=sorted({int(z['epic'])for z in csv.DictReader((D/'pdc_inputs.csv').open())if z['channel']=='46'and int(z['code'])==5})
 prior={str(a['epic'])+'_'+a['code']:a['sha256']for a in csv.DictReader((D/'pdc_inputs.csv').open())}
 ref={c:pdc.load(E,c)[0]['TIME']for c in r[E].train};entries=[];events=[]
 for e in ids:
  if r[e].train!=(5,18):continue
  curves=[]
  for c in r[e].train:
   x,m=pdc.load(e,c);assert m['sha256']==prior[f'{e}_{c}']
   f,t,q=x['PDCSAP_FLUX'].astype(float),x['TIME'],x['SAP_QUALITY']
   # All targets use identical detector cadences. Transfer the target
   # barycentric clock to avoid differencing spacecraft delays across the tile.
   assert len(t)==len(ref[c])and np.nanmax(abs(t-ref[c]))<.003
   k=np.isfinite(ref[c])&np.isfinite(t)&np.isfinite(f)&(f>0)&((q&1130799)==0)
   if k.sum()<200:continue
   curves.append((c,ref[c][k],(f[k]/np.median(f[k])-1.)*1e6,m))
  if len(curves)<2:continue
  a,b=stat2(event_windows(seq(curves),v,preserve=False),v)
  if a:entries.append(dict(epic=e,**a));events.extend(dict(epic=e,**row)for row in b)
 save(ROOT/'channel.csv',entries);save(ROOT/'channel_events.csv',events)
 others=[q for q in entries if q['epic']!=E];target=next(q for q in entries if q['epic']==E)
 return dict(eligible=len(others),target_z=target['z'],max_off_z=max(q['z']for q in others),max_abs_off_z=max(abs(q['z'])for q in others),median_off_z=np.median([q['z']for q in others]))
def phase_checks(v,s):
 rows=[]
 for label,curves in s.items():
  if label=='SAP':continue
  seq0=seq(curves)
  # A preselected phase spacing of ~30 minutes, only used as a descriptive
  # local comparison after searching periods and phases in these same data.
  for step in range(-640,641):
   offset=step*v['period']/1281.
   if 0<abs(offset)<.20:continue
   alt=dict(v,first=v['first']+offset,last=v['last']+offset)
   a,b=stat2(event_windows(seq0,alt,preserve=False),alt)
   if not a or a['n']<4:continue
   rows.append(dict(source=label,step=step,offset=offset,**a))
 save(ROOT/'phases.csv',rows)
 return {label:dict(n=len(vals),z=ref['z'],drops=int(sum(q['z']>=ref['z']for q in vals)),rises=int(sum(q['z']<=-ref['z']for q in vals)),max_off=max(q['z']for q in vals),min_off=min(q['z']for q in vals))
 for label in ('FCOR','PDC','K2SFF')for vals in [[q for q in rows if q['source']==label and q['step']]]for ref in [next(q for q in rows if q['source']==label and not q['step'])]}
def diagnostics_all(v):
 data=make_runs('everest',E)
 out=[]
 for j in [0,1,2,42,43]:
  c,t,y,sig,gap,flags=next(z for z in data if z[0]==(5 if j<3 else 18))
  row=event(t,y,sig,gap,flags,v['first']+j*v['period'],v['duration'],1)
  out.append(dict(campaign=c,cycle=j,**row))
 save(ROOT/'resets.csv',out)
 a,_=all_windows(data,v);return a
def calc(phase_grid=False):
 v=recover();s=sources(E);rows=trials(v,s)
 print('nominal',[(q['source'],round(q['z'],3),round(q['drop'],3))for q in rows if q['degree']==1 and q['bound']==4. and not q['keep_spikes']],flush=True)
 x,forecast=fit(v,seq(s['FCOR']))
 if DRAWS.exists():np.testing.assert_allclose(np.loadtxt(DRAWS,skiprows=1,delimiter=','),x,rtol=1.e-9,atol=1.e-9)
 else:
  buf=io.StringIO();np.savetxt(buf,x,delimiter=',',fmt='%.16g',comments='',header='epoch_bkjd,period_d,duration_d,ingress_fraction,depth_ppm');write(DRAWS,buf.getvalue().encode())
 print('forecast',np.median(x,axis=0),forecast['ess'],forecast['predictions'],flush=True)
 sensitivity={}
 for tag,skip in [('FCOR',True),('PDC',False),('K2SFF',False)]:
  alt,b=fit(v,seq(s[tag]),skip,power=15);sensitivity[tag]=b
  print('alt',tag,skip,np.median(alt,axis=0),flush=True)
 comp=channel(v);resets=diagnostics_all(v)
 print('channel',comp,'resets',resets,flush=True)
 out=dict(clock=v,forecast=forecast,sensitivity=sensitivity,channel=comp,resets=resets)
 if phase_grid:
  out['phase']=phase_checks(v,s)
  print('phase',out['phase'],flush=True)
 return out
if __name__=='__main__':
 q=calc('--phase'in sys.argv)
 if '--phase'in sys.argv:
  f=ROOT/'discovery.json';b=(json.dumps(q,indent=2,allow_nan=False,default=lambda v:v.item())+'\n').encode()
  if f.is_file():
   from verify_c16_pair import compare
   compare(q,json.loads(f.read_bytes()))
  else:write(f,b)
