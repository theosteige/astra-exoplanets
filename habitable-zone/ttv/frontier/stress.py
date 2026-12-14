"""Mechanisms for false alarms, stellar variability and local baselines."""
from evidence import *
from astropy.timeseries import LombScargle
import pandas as pd
from pathlib import Path
def rotation(rows,cand):
 freq=np.arange(1./95.,6.5,1./(5.*1550.))
 tt=[];yy=[];individual=[]
 for z,t,y,ys,err,*_ in rows:
  ok=(abs(residual(t,cand['P'],cand['E']))>1.05*cand['d'])
  y=y[ok];t=t[ok]
  if len(y)<100:continue
  scale=max(mad(y),4.)
  x=np.clip((y-np.median(y))/scale,-5,5)
  tt.append(t);yy.append(x)
  f=np.arange(1./52.,4.,.001)
  power=LombScargle(t,x).power(f,method='fast');i=np.argmax(power)
  individual.append(dict(q=z['q'],period=1./f[i],peak=power[i],scatter=scale))
 t,y=map(np.concatenate,(tt,yy));ls=LombScargle(t,y);power=ls.power(freq,method='fast')
 pk=find_peaks(power,distance=round(.0015/(freq[1]-freq[0])))[0]
 pk=pk[np.argsort(-power[pk])[:16]]
 peaks=[]
 for i in pk:
  p=cand['P'];f=freq[i];h=int(round(f*p));drift=(f-h/p)*np.ptp(t)
  peaks.append(dict(period=1./f,power=power[i],multiple=h,drift=drift))
 return dict(peaks=peaks,quarter=individual)
def compare(rows,u):
 variants={}
 for span,order in [(2.,1),(2.6,2),(3.1,1),(3.7,2),(4.5,3),(6.2,3)]:
  x=observations(rows,u,span,order);q=measure(x)
  variants[str(span)+'d_'+str(order)]=q
 return variants
def offsets(data,u):
 vals=[]
 for f in np.arange(-3.,3.01,.25):
  c=dict(u,E=u['E']+u['d']*f)
  q=measure(observations(data,c))
  vals.append(dict(offset=f,**q))
 sec=measure(observations(data,dict(u,E=u['E']+.5*u['P'])))
 return dict(offsets=vals,secondary=sec)
def nearest(row,cand):
 n=pd.read_csv(BASE/'neighbors.csv.gz',dtype={'dr4':str})
 x=n[n.KIC==int(row['KIC'])].iloc[0]
 d=pd.read_csv(BASE/'cone'/(x.cone+'.csv'),dtype={'source_id':str})
 cos=np.cos(np.radians(d.dec));d['x']=d.ra+d.pmra.fillna(0.)*(2011.-d.ref_epoch)/(3.6e6*cos)
 d['y']=d.dec+d.pmdec.fillna(0.)*(2011.-d.ref_epoch)/3.6e6
 target=d.loc[d.source_id==x.dr4].iloc[0]
 d['sep']=np.hypot((d.x-target.x)*np.cos(np.radians(target.y)),d.y-target.y)*3600.
 d=d[(d.sep>0.)&(d.sep<19.5)].sort_values('sep')
 out=[]
 for _,w in d.iterrows():
  ratio=10**(-.4*(w.phot_g_mean_mag-target.phot_g_mean_mag))
  if not np.isfinite(ratio):out.append(dict(source=w.source_id,sep=w.sep,no_flux=True));continue
  out.append(dict(source=w.source_id,sep=w.sep,delta_g=w.phot_g_mean_mag-target.phot_g_mean_mag,flux_ratio=ratio,required_eclipse=(1.+ratio)*cand['depth']*1e-6/ratio,pm_missing=bool(pd.isna(w.pmra)or pd.isna(w.pmdec))))
 return out
def main(k,i,source='scan',disk=None,folder=BASE/'stress'):
 a,_=allocation();s=load(BASE/source/f'{k}.json')
 u=s['dip'if i>0 else'bright'][abs(i)-1]
 x=prepare(k,disk)
 q=compare(x,u);r=rotation(x,u);b=offsets(x,u)
 ed=observations(x,u)
 star=dict(KIC=k,choice=i,source=source,trial=u,local=q,rotation=r,phases=b,observations=ed,neighbors=nearest(a[k],u),discovery_digest=s['discovery_arrays'])
 folder.mkdir(exist_ok=True)
 (folder/f'{k}_{i}_{source}.json').write_text(json.dumps(star,indent=1,allow_nan=False)+'\n')
 pt=lambda a:[round(z.get('nominal',0),1)for z in a]
 print('STAR',k,'choice',i,'P',round(u['P'],6),'rotation',[(round(v['period'],5),v['multiple'],round(v['drift'],2))for v in r['peaks'][:3]],flush=True)
 print('z',pt(q.values()),'noise',[round(v.get('safe_z',0),1)for v in q.values()],'sap',[round(v.get('sap_z',0),1)for v in q.values()],'sec',round(b['secondary'].get('nominal',0.),2),flush=True)
 print('profile',pt(b['offsets'][::2]),flush=True)
if __name__=='__main__':
 for spec in sys.argv[1:]:
  vals=spec.split(',')
  main(int(vals[0]),int(vals[1])if len(vals)>1 else 1,vals[2]if len(vals)>2 else 'scan')
