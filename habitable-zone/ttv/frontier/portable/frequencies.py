"""Test short-cycle activity in earlier rows, including harmonics under the trial period."""
from evidence import *
from astropy.timeseries import LombScargle
from scipy.signal import savgol_filter
from scipy.ndimage import median_filter
def data(rows,d):
 t=[];hy=[];fast=[]
 for _,time,flux,s,sd,*_ in rows:
  for ix in np.split(np.arange(len(time)),np.where(np.diff(time)>2.*LC)[0]+1):
   if len(ix)<61:continue
   y=flux[ix];w=min(95,max(23,round(d*9./LC)|1))
   if w>=len(y):w=(len(y)-2)|1
   smooth=savgol_filter(y,w,3,mode='mirror')
   approx=median_filter(y,7,mode='nearest')
   robust=approx+np.clip(y-approx,-5.*sd,5.*sd)
   light=robust-savgol_filter(robust,w,3,mode='mirror')
   fast.append(np.clip(light/max(sd,mad(light)),-5.,5.))
   hy.append(np.clip((y-smooth)/max(sd,mad(y-smooth)),-6.,6.))
   t.append(time[ix])
 return np.concatenate(t),np.concatenate(hy),np.concatenate(fast)
def check(k,i,source):
 trial=load(BASE/source/f'{k}.json')['dip'][i-1];p,e,d=map(trial.get,['P','E','d'])
 rows=prepare(k,extra=[(p,e,8.*d)])
 t,y,y_r=data(rows,d)
 f=np.arange(.12,16.,1./(5.*1540.));a=LombScargle(t,y_r);power=a.power(f,method='fast')
 ix=find_peaks(power,distance=35)[0];ix=ix[np.argsort(-power[ix])[:18]]
 peaks=[]
 for j in ix:
  near=round(f[j]*p)
  peaks.append(dict(period=1./f[j],f=f[j],n=near,cycles=(f[j]-near/p)*np.ptp(t),power=power[j],amplitude=np.sqrt(len(t)*power[j])))
 print(k,'P',p,[(round(float(v['period']),6),v['n'],round(float(v['cycles']),2),round(float(v['amplitude']),2))for v in peaks[:7]],flush=True)
 modes=np.arange(max(1,np.ceil(.12*p)),np.floor(16.*p)+1)
 h=a.power(modes/p,method='fast')
 ids=np.argsort(-h)[:15]
 print(k,'n/P',[(int(modes[j]),round(float(p/modes[j]),6),round(float((len(t)*h[j])**.5),2))for j in ids[:8]],flush=True)
 out=dict(trial=trial,n=len(t),peak=peaks,aligned=[dict(period=p/modes[j],n=int(modes[j]),power=h[j])for j in ids])
 (BASE/'stress'/f'{k}_{i}_{source}_spectrum.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':
 for z in sys.argv[1:]:
  k,i,s=z.split(',');check(int(k),int(i),s)
