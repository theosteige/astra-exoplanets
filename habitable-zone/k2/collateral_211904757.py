"""Inspect ExoFOP K2 data without treating different pipelines as new events."""
from exofop_211904757 import *
from injections_211904757 import frame,regression,window,calibrate,lin,pixels
from copy import copy
def intersect(d,cad):
 if np.unique(cad).size!=len(cad):raise RuntimeError('duplicated exposure number')
 _,i,j=np.intersect1d(d['CADENCENO'],cad,return_indices=True)
 return i,j
def archive_csv(fid,c):
 rows=list(csv.DictReader(line for line in local(fid).read_text().splitlines()if not line.startswith('#')))
 v,*_=pixels(c)
 e=np.array([int(r['cad'])for r in rows])
 t=np.array([float(r['t'])-2454833. for r in rows])
 assert t.min()>2290 and t.max()<3350
 i,j=intersect(v,e);assert len(i)>.95*len(rows)
 correct=v['TIME'][i];mask=np.array([r['fmask']=='False'for r in rows])
 out=[]
 for key in ['fsap','fdt_t_rollmed','fdt_t_roll_2D']:
  flux=np.array([float(r[key]or 'nan')for r in rows])[j]
  for time,tau in [('original',t[j]),('MAST',correct)]:
   use=mask[j]&np.isfinite(tau)&np.isfinite(flux)&(flux>0)
   x=tau[use];y=(flux[use]/np.median(flux[use])-1.)*1.e6
   out.append((key,time,c,x,y,dict(fid=fid)))
 return out,t[j]-correct
def k2phot():
 data={};timing=[]
 for key,c in [('440864',5),('753656',16)]:
  seqs,dt=archive_csv(key,c)
  timing.append(dict(file=key,camp=c,n=len(dt),**dict(zip(['p01','p50','p99'],np.nanpercentile(dt*1440.,[1,50,99])))))
  for tag,clock,cc,t,f,m in seqs:
   data.setdefault((tag,clock),[]).append((cc,t,f,m))
 save(FOP/'archive_clock_minutes.csv',timing)
 events=[];fits0=[];ep=np.median(drawtable(),axis=0)
 for (tag,clock),s in data.items():
  w=event_windows(seq(s),trial(),degree=1,bound=4.,preserve=False)
  ev=depths(w,ep)
  for c in [0,5,16]:
   a=weighted([q for q in ev if not c or q['campaign']==c])
   fits0.append(dict(column=tag,clock=clock,camp=c,**a))
  print(tag,clock,[round(q['z'],2)for q in ev],round(weighted(ev)['z'],3),flush=True)
  events.extend(dict(column=tag,clock=clock,**q)for q in ev)
 save(FOP/'k2phot_summary.csv',fits0);save(FOP/'k2phot_events.csv',events)
def raw16():
 a=frame(16);v,*_=pixels(16);ep=np.median(drawtable(),axis=0)
 with fits.open(local('755296'),memmap=False)as h:
  assert h[0].header['KEPLERID']==E and h[0].header['CHANNEL']==24 and h[0].header['CREATOR']=='kadenza'
  un=h[1].data
  assert np.all(un['QUALITY']==0) and np.all(un['POS_CORR1']==0)
  i,j=intersect(un,a.nos)
  assert len(i)>.98*len(a.nos) and np.max(abs(un['TIME'][i]-a.t[j]))<.003
  raw=un['FLUX'][i].astype(float)
 idx=tuple(a.grid.T[::-1]);frame_flux=raw[(slice(None),)+idx]
 # Use only pixels with a finite, stable median count well away from the
 # target. Bright edges can include the neighbor's wings.
 grid_y,grid_x=np.indices(raw.shape[1:]);dist=np.hypot(grid_x-a.ref[0],grid_y-a.ref[1])
 finite=np.isfinite(raw).sum(0)>.97*len(i)
 bg=(dist>2.85)&finite
 bg[4:,7]=False
 assert sum(bg.ravel())>8
 table=[]
 for method in ['median','mean']:
  b=copy(a);b.nos=a.nos[j];b.x=a.x[j];b.t=a.t[j]
  sky=(np.median if method=='median'else np.mean)(raw[:,bg],axis=1)
  b.F=frame_flux-sky[:,None]
  # Per-pixel uncertainties only regularize the empirical covariance.
  # The kadenza FLUX_ERR values lack a long-cadence integration correction.
  b.err=a.err[j]
  k=np.isfinite(b.F).all(axis=1)
  for field in ('nos','x','t','F','err'):setattr(b,field,getattr(b,field)[k])
  blocks=[]
  for cj in CYCLES[16]:
   center=ep[0]+cj*ep[1]
   z=window(b,regression(b,center,ep),center,ep);z.j=cj;calibrate(z);blocks.append(z)
  for tag in ['full','pipeline','1.67','2.35']:
   for jj in [-1,*CYCLES[16]]:
    result=lin([z for z in blocks if jj<0 or z.j==jj],tag)
    table.append(dict(sky=method,model=tag,cycle=jj,**result))
    if jj<0:print('kadenza',method,tag,np.round([result[k]for k in ['estimate','z','east_fit','north_fit','delta_chisq']],3),flush=True)
 save(FOP/'kadenza.csv',table)
if __name__=='__main__':attachments();k2phot();raw16()
