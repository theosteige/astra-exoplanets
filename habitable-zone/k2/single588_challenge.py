"""Campaign 6 event controls for EPIC 212621588. There is no test access."""
import csv
from single588_pixels import *
from isolated_checks import channels,source
from nearby_motion import local
from search import raw,STEP,templates
from scipy.signal import find_peaks
from astropy.timeseries import LombScargle
from rank_k2 import bounds
def event(t,f,tc=T0,duration=D0,degree=1,bound=4.):
 t=np.asarray(t,dtype=float);f=np.asarray(f,dtype=float)
 gap=np.diff(t)<1.5*CAD
 if gap.sum()<50 or np.sum(abs(t-tc)<duration)<4:return
 sig=max(1.e-4,mad(np.diff(f)[gap])/np.sqrt(2.))
 w=win(t,f,sig,tc,duration,degree,bound)
 if not w:return
 w.camp=6;w.j=0
 return diagnostics(w,tc,1.,duration,.13)
def alternate(a,name,restore=False,n=64):
 d=a.all;pos=np.column_stack([d['POS_CORR1'],d['POS_CORR2']]).astype(float)
 t=d['TIME'].astype(float);q=d['QUALITY'].astype(int)
 use=a.accepted.copy()&(q==0)
 if restore:
  sel=np.flatnonzero((q==16384)&np.isfinite(t))
  sel=sel[(sel>0)&(sel<len(t)-1)]
  sel=sel[use[sel-1]&use[sel+1]&((t[sel+1]-t[sel-1])<.043)]
  pos[sel]=.5*(pos[sel-1]+pos[sel+1]);use[sel]=True
 z=d['FLUX'][:,a.use].astype(float)
 if name=='raw':z=d['RAW_CNTS'][:,a.use].astype(float)
 if name=='raw_bg':z=z+d['FLUX_BKG'][:,a.use].astype(float)
 if name=='sky':z=d['FLUX_BKG'][:,a.use].astype(float)
 if name[0]=='r'and name[1:].replace('.','').isdigit():
  keep=np.linalg.norm(a.g-a.xy[0],axis=1)<float(name[1:])
 elif name=='all':keep=np.ones(len(a.g),dtype=bool)
 elif name=='core':keep=np.argsort(-np.nanmedian(z[use],axis=0))[:2]
 else:keep=a.mask
 f=z[:,keep].sum(axis=1)
 use&=np.isfinite(f+pos.sum(axis=1))&(f>0)
 x=pos[use];g,l=local(t[use],f[use],x[:,0],x[:,1],days=.28,scale={38:.055,64:.085,96:.14}[n],span={38:8.,64:20.,96:24.}[n],neighbors=n)
 good=l<.25
 return t[use][good],g[good],l[good]
def quality(a):
 d=a.all;pdc,_=source(E,6,'PDC')
 rows=[]
 for j in np.flatnonzero(abs(d['TIME']-T0)<.40):
  x=d[j]
  pp=np.nanargmin(abs(pdc['TIME']-x['TIME']));assert abs(pdc['TIME'][pp]-x['TIME'])<.0001
  def value(k):
   z=x[k]
   return float(z)if np.isfinite(z)else None
  def total(k):
   y=x[k][a.use]
   return float(np.sum(y))if np.isfinite(y).all()else None
  v=pdc['PDCSAP_FLUX'][pp]
  rows.append(dict(cadence=int(x['CADENCENO']),bkjd=float(x['TIME']),quality=int(x['QUALITY']),used=bool(a.accepted[j]),
   x=value('POS_CORR1'),y=value('POS_CORR2'),raw_sum=total('RAW_CNTS'),calibrated_sum=total('FLUX'),bkg_sum=total('FLUX_BKG'),
   pdc_flux=float(v)if np.isfinite(v)else None,rb_max=float(np.nanmax(x['RB_LEVEL'])),cosmic_samples=int(np.isfinite(x['COSMIC_RAYS']).sum())))
 save(F/'quality.csv',rows)
def counterparts(a):
 rows=[]
 for e,r in sample().items():
  if 6 not in r.train or e in (E,212563850,212563954):continue
  coord=a.meta['sky'];dist=(np.array([float(r.ra),float(r.dec)])-coord)*[3600*np.cos(np.deg2rad(coord[1])),3600]
  xy=a.origin+a.xy[0]+np.linalg.solve(a.sky,dist)
  if not (32<xy[0]<1090 and 38<xy[1]<1010 and np.linalg.norm(dist)>300.):continue
  for c,t,y,m in raw(r):
   if c!=6:continue
   v=event(t,y)
   if v:rows.append(dict(epic=e,x=xy[0],y=xy[1],url=m['url'],sha256=m['sha256'],**v))
 save(F/'controls.csv',rows);s=np.array([v['z']for v in rows])
 print('Projected channel',len(s),'median',np.median(s),'range',s.min(),s.max(),flush=True)
def searches(data):
 peaks=[];tests=[];rot=[]
 quiet=sorted(list(csv.DictReader((F/'quiet.csv').open())),key=lambda v:-float(v['z_nominal']))[:5]
 candidates=[T0,2403.2277767779997,2412.661233378]+[float(q['center'])for q in quiet]
 for label,(t,f)in data.items():
  t=np.ascontiguousarray(t);f=np.ascontiguousarray(f);sig=mad(np.diff(f)[np.diff(t)<.03])/np.sqrt(2.)
  keep=abs(t-T0)>.17
  rng=np.clip(f,-4.*mad(f),4.*mad(f))
  fr,pwr=LombScargle(t[keep],rng[keep]).autopower(minimum_frequency=.02,maximum_frequency=6.,samples_per_peak=12)
  p=find_peaks(pwr,distance=15)[0];p=p[np.argsort(-pwr[p])[:10]]
  rot.extend(dict(source=label,period=1./fr[i],power=pwr[i])for i in p)
  ref=t[0];n=int(np.ptp(t)/STEP)+1
  _,_,z,w,cov,scatter=templates((t,f,sig,[]),6,ref,n,D0)
  grid=ref+np.arange(len(z))*STEP
  for sign in [1,-1]:
   k=find_peaks(np.where((w>0)&(cov>.61)&(scatter<2.5),sign*z,-1.e6),distance=int(.4/STEP))[0]
   for i in k[np.argsort(-sign*z[k])[:10]]:peaks.append(dict(product=label,sign=sign,center=grid[i],z=z[i],depth=z[i]/w[i],support=cov[i],scatter=scatter[i]))
  for u in candidates:
   v=event(t,f,u)
   if v:tests.append(dict(product=label,**v))
 for key,table in [('other',tests),('peaks',peaks),('rotation',rot)]:save(F/(key+'.csv'),table)
def run():
 a=frame();data,_=channels((E,C));quality(a);counterparts(a);searches(data);table=[];near=[]
 for name in ('mission','core','r1.50','r2.00','r2.75','all','raw','raw_bg','sky'):
  for n in [38,64,96]:
   for restored in [False,True]:
    t,y,l=alternate(a,name,restored,n)
    if n==64 and name in ('mission','core','all','raw','sky'):
     for j in np.flatnonzero(abs(t-T0)<.35):near.append(dict(aperture=name,restored=restored,time=t[j],flux_ppm=y[j],leverage=l[j]))
    for deg,b in [(1,4.),(2,2.85),(2,4.0)]:
     u=event(t,y,degree=deg,bound=b)
     if u:table.append(dict(aperture=name,restored=restored,neighbors=n,degree=deg,bound=b,**u))
     if n==64 and deg==1 and u:print(name,restored,'depth',round(u['depth']),'z',round(u['z'],2),'chi',round(u['chi'],2),'n',u['n'],flush=True)
 save(F/'apertures.csv',table);save(F/'pointing.csv',near)
if __name__=='__main__':run()
