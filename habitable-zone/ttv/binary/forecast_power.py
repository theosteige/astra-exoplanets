"""Approximate recurrence power on three sets of time-shifted discovery quarters only."""
from family import calculate,center
from discovery import loaded,BASE
from filtering import shape,mask,residual,LC
from design import rows,save
import verify_score as v
import numpy as np,math,json

def survey(k,obj):
 cal={int(z['q']):(float(z['start']),float(z['end']))for z in rows(BASE/'calendar.csv')}
 data={z['q']:(z,t,s,p)for z,t,s,p in loaded(k)}
 assert set(data).isdisjoint(obj['use'])
 seen=set()
 for group in range(3):
  curves=[];qmap={}
  for q in obj['use']:
   a,b=cal[q]
   source=min((i for i in data if i not in seen and (i-q)%4==0),key=lambda i:(abs(cal[i][1]-cal[i][0]-b+a),i))
   seen.add(source);z,t,s,p=data[source]
   good=np.ones(len(t),bool)
   for per,ep,h in mask(k):good&=abs(residual(t,per,ep))>h
   t=t[good];s=s[good];p=p[good]
   shift=.5*(a+b-cal[source][0]-cal[source][1]);t=t+shift
   good=(t>a)&(t<b)
   m=dict(z,q=q)
   curves.append((m,t[good],s[good],p[good]))
   qmap[str(q)]=dict(source=source,shift=shift,n=int(good.sum()))
  yield group,qmap,[v.quarter(*x)for x in v.selected(obj,curves)]
def run():
 obj=calculate()['8845205'][0];pred=obj['prediction'];p,e,d=pred['nominal']
 seed=5608845205;rng=np.random.default_rng(seed);records=[];summary=[]
 N=256
 # These are simulated placements into the prior D light curves, with projected baseline and robust scale.
 # Retain exactly the posterior draw of (P,E,A,B,d) for each realization and add 30 min random event jitter.
 for g,source,quarters in survey(8845205,obj):
  bank=v.phasebank(pred,quarters,trials=3072)
  noises={w['q']:w['scale'][0]for w in bank['noise']}
  epochs=rng.uniform(-.47*p,.47*p,N);draw=rng.integers(0,len(pred['sample']),N)
  u=np.array(pred['sample'])[draw]
  info=np.zeros(N);num=np.zeros(N);coupling=np.zeros(N)
  events=np.zeros(N,int);blocks=np.zeros(N,int)
  for q,t,yy,sd in quarters:
   y=yy[:,0];sigma=noises[q];present=np.zeros(N,int)
   for n in range(math.floor((t[0]-e)/p)-1,math.ceil((t[-1]-e)/p)+2):
    x0=center(pred,n);ctr=x0+epochs;ticks=(t[0]<ctr)&(ctr<t[-1])
    if not ticks.any():continue
    jit=rng.normal(size=N)*pred['jitter_minutes']/1440.
    pattern=v.template(pred,n)
    mesh,H=pattern
    norm=np.trapezoid(H,mesh)*d/LC
    for j in np.flatnonzero(ticks):
     a,b=np.searchsorted(t,ctr[j]+np.array([-1.,1.])*3.15*d)
     x=(t[a:b]-ctr[j])/d
     if len(x)<.6*6.3*d/LC or sum(x<-.65)<2 or sum(x>.65)<2:continue
     h=np.interp(x,mesh,H,left=0.,right=0.)
     if h.sum()<.52*norm:continue
     X=np.column_stack([np.ones(len(x)),x,x*x]);h-=X@np.linalg.lstsq(X,h,rcond=None)[0]
     I=h@h
     if I<=max(.23,.14*norm):continue
     tr=shape(t[a:b]-center(pred,n,u[j])-epochs[j]-jit[j],u[j,2])
     data=y[a:b];w=1./sigma**2
     residue=data-X@np.linalg.lstsq(X,data,rcond=None)[0]-h*(h@data)/I
     w/=max(1.,np.std(residue)/(1.25*sd[0]))**2
     info[j]+=w*I;num[j]+=w*(h@data);coupling[j]+=w*(h@tr);events[j]+=1;present[j]=1
   blocks+=present
  valid=(blocks>=2)&(events>=3)&(info>0.)
  for ppm in [pred['mean'][3],270.,350.]:
   for sign in [1,-1]:
    scale=np.sqrt(np.maximum(1.e-20,info))
    zs=(sign*num+ppm*coupling)/scale
    expected=ppm*coupling/scale
    row=dict(group=g,depth=ppm,sign=sign,N=N,covered=int(valid.sum()),q_discovery=[z['source']for z in source.values()],n_med=float(np.median(events)),z_med=float(np.median(expected[valid])),z_noise_std=float(np.std((num/scale)[valid])),z_matched=float(np.median(zs[valid])),primary=int(sum((zs>=4.6)&valid)))
    summary.append(row);print('D group',g,round(ppm,1),sign,'median E[z]',round(row['z_med'],3),'pass threshold',row['primary'],'of',N,flush=True)
    for j in range(N):records.append(dict(group=g,draw_id=j,depth=ppm,sign=sign,sample_index=int(draw[j]),phase=epochs[j],events=events[j],quarters=blocks[j],expected=expected[j],signal=zs[j],covered=bool(valid[j])))
 saved=dict(seed=seed,limitation='Synthetic phase placements on discovery quarters with the same detector roll. Calendar positions only, no actual test timestamps. The primary score only, fixed estimated variance scale. Does not predict the complete gate or imply non-detection power.',summary=summary)
 save(BASE/'forecast_power.csv.gz',records)
 (BASE/'forecast_power.json').write_text(json.dumps(saved,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':run()
