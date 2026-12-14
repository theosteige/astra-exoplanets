"""Characterize comparable positive and inverted hypotheses on discovery data only."""
from checkpoint import *
from discovery import loaded
from astropy.timeseries import LombScargle
from scipy.signal import find_peaks
from collections import defaultdict
from engine import *
from freeze import digest
def cases(base=BASE):
 return [x for x in rows(base/'evidence_stress.csv')if x['gate']=='True'and float(x['score'])>=6.30]
def light(data):
 compact=[];unmasked=[]
 for z,t,y,s,noise,*_ in data:
  # Daily binned points with the quarter offset removed
  x=np.floor(t*5).astype(int);u,j,c=np.unique(x,return_inverse=True,return_counts=True)
  m=np.abs(y)<6*max(noise,mad(y));h=np.bincount(j,weights=m)
  ww=np.bincount(j,weights=y*m)/np.maximum(1.,h)
  ii=h>2
  compact.append(((u[ii]+.5)/5.,ww[ii]-np.median(ww[ii])))
  unmasked.append(np.percentile(y,[10.,90.]))
 t,y=[np.concatenate(v)for v in zip(*compact)]
 f,p=LombScargle(t,y).autopower(minimum_frequency=1/75.,maximum_frequency=1.75,samples_per_peak=5)
 cand=find_peaks(p)[0];cand=sorted(cand,key=lambda k:-p[k])
 indices=[]
 for j in cand:
  if all(abs(f[j]-f[u])>2./(np.ptp(t)) for u in indices):indices.append(j)
  if len(indices)>=6:break
 out=[dict(period=float(1./f[j]),power=float(p[j]))for j in indices]
 return dict(peaks=out,amp=float(np.median(np.diff(unmasked,axis=1))))
def comparison(u,g,where):
 e=[]
 for model in g['peaks'][:3]:
  a=model['period'];corr=[]
  for n in range(1,13):
   for m in (1,2,3):
    if abs(n*u['P']**-1-m/a)<2./1450.:
     corr.append([n,m])
  e.append(corr)
 return e
def stats(data,u):
 ev,r=safe(data,u)
 return dict(metrics=r,events=ev)
def nearby(data,u):
 # Test both possible twice-period trains and the hidden half-period interleaved events.
 # For a shifting clock evaluate double-period by partitioning the actual model.
 ev=observations(data,u)
 doubles=[measure([v for v in ev if v['n']%2==i])for i in [0,1]]
 if not u['k']:
  interleaved=stats(data,dict(u,E=u['E']+.5*u['P']))
 else:
  # n+1/2 perturbation phase for the true period P/2. An exploratory stress, not a fitted alias.
  phi=math.pi*(u['P']*u['k']/u['inner']-u['j'])
  a=u['A']*math.cos(phi)-u['B']*math.sin(phi);b=u['A']*math.sin(phi)+u['B']*math.cos(phi)
  interleaved=stats(data,dict(u,E=u['E']+.5*u['P'],A=a,B=b))
 nominal=stats(data,dict(u,k=0,j=0,A=0.,B=0.,inner=0.))
 return dict(doubled=doubles,half_extra=interleaved,static=nominal)
def common(root,cases,items):
 # No comparison against a future date of the subject or against pixels.
 pool=allocation()[0]
 requested=defaultdict(list)
 for item in cases:
  x=items[item['key']];u=x['template']
  for z in x['primary']['events']:
   requested[int(z['q'])].append((item['key'],int(item['KIC']),u['sign'],z['t'],u['d']))
 out=defaultdict(list)
 for k,r in pool.items():
  data=prepare(k,root/'derived')
  for v in data:
   z,t,y,s,sd,*etc=v
   for name,other,sg,center,d in requested[int(z['q'])]:
    if k==other:continue
    obs=observations([v],dict(P=3000.,E=center,d=d,sign=sg))
    if not obs:continue
    obj=obs[0]
    out[(name,center)].append([k,z['CHANNEL'],obj['signal'],obj['sap']/obj['se']])
 return {name:[dict(center=t,n=len(obs),count_above3=sum(z>3. for k,c,z,s in obs),count_below3=sum(z< -3. for k,c,z,s in obs),median_z=float(np.median([z for k,c,z,s in obs])),largest=max(obs,key=lambda v:v[2]))for (id,t),obs in sorted(out.items())if id==name]for name in items}
def run(root):
 pending=cases(root);items={};stars={};reference={}
 for item in pending:
  name=item['key'];k=int(item['KIC']);s=load(root/f'scan/{k}.json');u=s[item['group']][int(item['idx'])]
  t=prepare(k,root/'derived')
  if k not in stars:
   stars[k]=light(t)
   reference[k]=[]
   for r in rows(BASE/'masks.csv'):
    if int(r['kepid'])!=k:continue
    # Measure published clocks using this target's original discovery data alone, masking only unrelated clocks.
    from filtering import mask
    ref=dict(P=float(r['period']),E=float(r['epoch']),d=float(r['hours'])/24.,sign=1)
    original=mask(k);usable=tuple(v for v in original if abs(v[0]/ref['P']-1)>.002)
    # Use all descriptions within 0.2% of the published period to avoid any change in input observations.
    E=[]
    for h,tu,sa,pa in loaded(k,root/'derived'):
     ok=np.ones(len(tu),bool)
     for p,ep,win in usable:ok&=abs(residual(tu,p,ep))>win
     tu,sa,pa=tu[ok],sa[ok],pa[ok];y=(1.-pa/np.median(pa))*1e6;sb=(1.-sa/np.median(sa))*1e6/max(.15,h['CROWDSAP']or 1.)
     sd=mad(np.diff(y)[np.diff(tu)<1.1*LC])/math.sqrt(2.)
     E.extend(observations([(h,tu,y,sb,sd,None,None,None,None)],ref))
    reference[k].append(dict(label=r['label'],period=ref['P'],fit=measure(E)))
  items[name]=dict(template=u,rotation_proximity=comparison(u,stars[k],None),primary=stats(t,u),other=nearby(t,u))
 comm=common(root,pending,items)
 for name,res in items.items():
  res['common']=comm[name];k=int(name.split('_')[0]);rot=stars[k]
  print(name,'P_rot=',round(rot['peaks'][0]['period'],3),'power=',round(rot['peaks'][0]['power'],3),'alias',res['rotation_proximity'],'secondary_z',round(res['other']['half_extra']['metrics'].get('nominal',0.),2),'common max',max([w['count_above3']for w in res['common']]+[0]),'nominal',round(res['other']['static']['metrics'].get('nominal',0.),2),'inner',[(x['label'],round(x['fit'].get('nominal',0.),2))for x in reference[k]])
 result=dict(roster=digest(BASE/'roster.csv'),selection=digest(root/'evidence_stress.csv'),rotation=stars,primary=items,known=reference)
 (root/'follow.json').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
