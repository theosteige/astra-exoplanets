"""Re-extract the two discovery pixel series through the prespecified apertures."""
from nearby_pixels_fetch import F,CASES,load,sha,LOCK
from nearby_motion import local,shape,shift_scores,stat2,event_windows,margins,save,mad,parity
import json,math,numpy as np
from pathlib import Path
PIN='84f408ef880c51effb5af3e510c4a55815df553c68d76f5b3d54696110b3446a'

def extract(e):
 t,p,q,x,y,ap,xy,v,source=load(e,PIN)
 k=np.isfinite(t+x+y)&((q&1130799)==0)
 t,p,q,x,y=t[k],p[k],q[k],x[k],y[k]
 good=np.mean(np.isfinite(p),axis=0)>.99
 rows,cols=np.where(good);z=p[:,good];missing=~np.isfinite(z)
 cx,cy=xy;dx=cols[None,:]-cx-x[:,None];dy=rows[None,:]-cy-y[:,None]
 rho=np.hypot(dx,dy);fixed=np.hypot(cols-cx-np.median(x),rows-cy-np.median(y))
 med=np.nanmedian(z,axis=0);outer=fixed>3.2
 if np.sum(outer)>=7:
  near=outer&(abs(med-np.median(med[outer]))<max(8.,3.*mad(med[outer])))
 else:near=np.zeros_like(outer)
 sky=[('pipeline',np.zeros(len(t)))]
 if np.sum(near)>=6:sky.append(('local',np.nanmedian(z[:,near],axis=1)))
 z[missing]=0.
 weights=[('mission',0.,np.tile(((ap[good]&2)>0).astype(float),(len(t),1)))]
 for mode,r in [('fixed',np.broadcast_to(fixed,rho.shape)),('moving',rho)]:
  for radius in (1.2,1.7,2.25,2.8):weights.append((mode,radius,np.clip(radius+.5-r,0.,1.)))
 for name,radius,w in weights:
  area=np.sum(w,axis=1);valid=(np.sum(missing*w,axis=1)<.01)&(area>0.)
  raw=np.sum(z*w,axis=1)
  for sky_mode,baseline in sky:
   flux=raw-area*baseline
   use=valid&np.isfinite(flux)&(flux>0)
   if use.sum()<300:continue
   f=flux[use];u=t[use];a=x[use];b=y[use];flags=q[use]
   corr,lev=local(u,f,a,b,scale=.085,span=20.,neighbors=64)
   for quality,mask in [('hard',np.ones(len(u),bool)),('strict',flags==0)]:
    if mask.sum()<200:continue
    view=u[mask];arr=corr[mask]
    sig=max(8.,mad(np.diff(arr)[np.diff(view)<1.45*.02043348])/math.sqrt(2.))
    key=dict(epic=e,campaign=v['camp'],aperture=name,radius=radius,sky=sky_mode,quality=quality)
    vals=dict(n_obs=len(arr),sigma=sig,aperture_flux=float(np.median(f[mask])),area=float(np.median(area[use][mask])),n_sky=int(near.sum()),high_leverage=float(np.mean(lev[mask]>1.)))
    yield key,vals,[(v['camp'],view,arr,sig)],v,source
def run():
 records=[];windows=[];sources={}
 for e in CASES:
  for key,vals,data,v,source in extract(e):
   sources[e]=source;v=dict(v)
   p=v['period'];end=data[0][1][-1]
   v['last']=v['first']+p*math.floor((end-v['first']+.5*v['duration'])/p)
   controls=shift_scores(data,v)
   for degree,bound,sec in [(1,4.,False),(2,2.85,False),(1,4.,True)]:
    a=dict(v,first=v['first']+sec*.5*v['period'])
    w=event_windows(data,a,degree,bound,preserve=True)
    m,ev=stat2(w,a)
    if not m:continue
    lab=dict(**key,degree=degree,bound=bound,secondary=sec)
    records.append(dict(**lab,**vals,**m,**parity(ev),**margins(w,a),primary_phase_z=controls['calibrated'],primary_rank=controls['dimming_rank'],primary_anti_rank=controls['brightening_rank'],nphase=controls['nphase']))
    windows.extend({**lab,**j}for j in ev)
    if degree==1 and not sec and key['quality']=='hard'and key['sky']=='pipeline':
     print(e,key['aperture'],key['radius'],round(vals['sigma']),round(m['depth']),round(m['z'],2),round(m['drop'],2),round(controls['calibrated'],2),round(parity(ev)['parity'],2),flush=True)
 save(F/'apertures.csv',records);save(F/'events.csv',windows)
 file=F/'sources.json';content=(json.dumps(sources,indent=2)+'\n').encode()
 if file.is_file():
  prior=json.loads(file.read_bytes())
  for e,x in sources.items():assert prior[str(e)]['sha256']==x['sha256']
 else:file.write_bytes(content)
if __name__=='__main__':run()
