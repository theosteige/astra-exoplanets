"""Retrospective Kepler-1492 D only. Explicitly disallow all test visits, including already scored data."""
from pathlib import Path
import sys, hashlib, json, math
BASE0=Path(__file__).resolve().parent
R=BASE0.parent/'relay'
sys.path.insert(0,str(R))
from diagnostic import discovery, mask, residual, observations, safe, measure, mad, LC, H, LombScargle, np
K=5780930
assert H=='bb399e8305b0f2be97e9e94c4175da53ec307d15f88fdbb631fab977bbf4b49d'
D=(1,3,4,5,6,7,8,10,12,13,14,15,17)
v,data=discovery(K);u=v['linear_dip'][0]
assert tuple(m['q'] for m,*_ in data)==D
p,e,d=u['P'],u['E'],u['d']
assert p==120.15194166436356 and abs(e-838.4261798146298)<1.e-8 and u['sign']==1
inner,ep,w=mask(K)[0]
assert all((abs(residual(t,inner,ep))>w).all()for m,t,*_ in data)
ev,total=safe(data,u)
assert len(ev)==len({i['q']for i in ev})==7
assert all(item['q'] in D for item in ev)
E={i['q']:i for i in ev}
def inputs():
 files=['allocation.json','roles.csv.gz','masks.csv',f'scan/{K}.json',f'derived/{K}.npz',f'derived/{K}.json','diagnostic.py','evidence.py','filtering.py','discovery.py','engine.py','design.py','freeze.py','usp.py']
 return {z:hashlib.sha256((R/z).read_bytes()).hexdigest()for z in files}
def robust(X,y):
 good=np.ones(len(y),bool)
 for _ in range(5):
  beta=np.linalg.lstsq(X[good],y[good],rcond=None)[0]
  r=y-X@beta
  z=np.abs(r-np.median(r))
  good=z < max(1.,4*mad(r))
 return beta,good
def binq(m,t,y):
 use=abs(residual(t,p,e))>1.5*d
 t,y=t[use],y[use]
 n,idx=np.unique(np.floor(8*t).astype(int),return_inverse=True)
 count=np.bincount(idx);ok=count>=3
 t0=np.bincount(idx,weights=t)[ok]/count[ok]
 y0=np.bincount(idx,weights=y)[ok]/count[ok]
 x=(t0-t0.mean())/np.ptp(t0)
 X=np.stack([np.ones(len(x)),x,x*x],axis=1)
 beta,g=robust(X,y0)
 return m['q'],t0[g],(y0-X@beta)[g]
def peaks(series):
 t=np.hstack([v[1] for v in series]);y=np.hstack([v[2] for v in series])
 ls=LombScargle(t,y)
 f=np.arange(1/80.,1/.5,1/(15*np.ptp(t)))
 z=ls.power(f)
 def info(freq):
  t0=ls.model_parameters(freq)
  return dict(P=1./freq,amplitude=float(np.hypot(*t0[1:])),power=float(ls.power(freq)),window=float(abs(np.exp(2j*np.pi*t*freq).mean())**2))
 ordered=[]
 for i in np.argsort(-z):
  if all(abs(f[i]-1./j['P'])>1.50/np.ptp(t)for j in ordered):ordered.append(info(f[i]))
  if len(ordered)==10:break
 checks=[]
 for a in [inner,17.12,p/7,p/14.,17.12/2,34.24,2*p/7]:
  subset=np.nonzero(abs(f-1./a)<=1./np.ptp(t))[0]
  checks.append(dict(**info(1/a),nearby=info(f[subset[np.argmax(z[subset])]])))
 return dict(peaks=ordered,explicit=checks,bins=len(t))
def models(period,nh=2):
 """Fit slowly varying sinusoids per quarter, excluding every event ±1.5 durations."""
 records=[]
 cleaned=[]
 for meta,t,y,s,err,*rest in data:
  q=meta['q']
  x=(t-t.mean())/np.ptp(t)
  t0=E[q]['t'] if q in E else t.mean()
  phase=2*np.pi*(t-t0)/period
  cyc=np.stack([g(j*phase)for j in range(1,nh+1)for g in [np.cos,np.sin]],axis=1)
  X=np.c_[np.ones(len(x)),x,x**2,cyc]
  good=abs(residual(t,p,e))>1.5*d
  rot=[]
  for stream in (y,s):
   beta,_=robust(X[good],stream[good]);beta=beta[3:]
   rot.append(cyc@beta)
   if q in E:
    # Evaluate relative to all rotation phases using the same quarter fit.
    a=np.arange(4096)*2*np.pi/4096
    phi=np.stack([g(j*a)for j in range(1,nh+1)for g in [np.cos,np.sin]],axis=1)@beta
    if len(rot)==1:records.append(dict(q=q,n=E[q]['n'],t=float(t0),depth=E[q]['depth'],aperture=E[q]['sap']))
    records[-1]['pdc' if len(rot)==1 else 'sap']=dict(cos=float(beta[0]),sin=float(beta[1]),
       phase=float(np.arctan2(-beta[1],beta[0])/(2*np.pi)),dim_at_center=float(phi[0]),
       dim_percentile=float(np.mean(phi<=phi[0])),amplitude=float(np.hypot(*beta[:2])),span=float(np.ptp(phi)))
  cleaned.append((meta,t,y-rot[0],s-rot[1],err,*rest))
 sev,sresult=safe(cleaned,u)
 for rec,x in zip(records,sev):
  assert rec['q']==x['q']
  rec['delta']=float(rec['depth']-x['depth']);rec['delta_sap']=float(rec['aperture']-x['sap'])
 def concentration(key):
  vals=[i[key]for i in records]
  angles=np.exp(2j*np.pi*np.array([z['phase']for z in vals]))
  dims=np.array([z['dim_at_center']for z in vals])
  ranks=np.array([z['dim_percentile']for z in vals])
  return dict(mean_phase_length=float(abs(np.mean(angles))),mean_percentile=float(ranks.mean()),percentiles=[round(x,4)for x in ranks.tolist()],
    on_faint_half=int(np.sum(ranks>.5)),on_faint_quartile=int(np.sum(ranks>.75)),dimmer_count=int(np.sum(dims>0.)))
 return dict(period=period,nh=nh,events=records,pdc=concentration('pdc'),sap=concentration('sap'),corrected=sresult)
def additional(period):
 # At trial fundamental and comparator. Exclude ANY window crossing a candidate's ±3.2d-duration fit.
 a=observations(data,dict(u,P=period)); kept=[x for x in a if abs(residual(x['t'],p,e))>7*d]
 return dict(period=period,excluded=len(a)-len(kept),summary=measure(kept),additional=kept,
             by_offset=[measure([x for x in kept if x['n']%7==j])for j in range(7)])
def replay():
 out=dict(KIC=K,allocation=H,roles=list(D),inputs=inputs(),inner=[inner,ep,w],clock=u,
          original=total,transits=ev,LS={},models=[],additional=[])
 for i,key in [(2,'pdc'),(3,'sap')]:
  x=peaks([binq(row[0],row[1],row[i])for row in data])
  out['LS'][key]=x
  print(key,'peaks',[(round(a['P'],5),round(a['power'],4))for a in x['peaks'][:4]],'at P, ratio',[(round(a['P'],4),round(a['power'],4))for a in x['explicit'][:3]])
 for period in [17.12,p/7,inner]:
  for nh in [1,2,3]:
   fit=models(period,nh)
   out['models'].append(fit)
   print(round(period,6),nh,'PDC phase concentration, mean pct, faint half, quartile',*[round(float(fit['pdc'][k]),3)for k in ['mean_phase_length','mean_percentile','on_faint_half','on_faint_quartile']],'after z',round(fit['corrected']['nominal'],4),round(fit['corrected']['sap_z'],4))
  z=additional(period);out['additional'].append(z)
  print('non-overlap',z['excluded'],z['summary'].get('events',0),round(z['summary'].get('nominal',0.),2),round(z['summary'].get('sap_z',0.),2))
 (BASE0/'activity.json').write_text(json.dumps(out,allow_nan=False,indent=1)+'\n')
if __name__=='__main__':replay()
