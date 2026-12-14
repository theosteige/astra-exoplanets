"""Adversarial K2 sky-location fits for the nearest Gaia neighbor.

Profile an arbitrary positive flux removed at the neighbor, independent of
its observed magnitude or eclipse depth. This sidesteps passband conversions
when eliminating a known neighbor on spatial information alone.
"""
from prf_211904757 import *
from collections import defaultdict
TARGET='660995883467817472';DR4='4c80a63f9b286c01650b1da767f1e34e8a01af3019366a530ded3451222c83c3'
def catalog():
 p=BASE/'gaia.csv';meta=json.loads(p.with_suffix('.csv.meta').read_bytes())
 assert sha(p.read_bytes())==meta['sha256']==DR4 and 'gaiadr4.gaia_source' in meta['url']
 rows=list(csv.DictReader(p.open()));assert any(r['source_id']==TARGET for r in rows)
 return rows
def delta(r,t):
 sky=stellar_pos(t);dt=Time(t+2454833.,format='jd',scale='tdb').jyear-float(r['ref_epoch'])
 dec=float(r['dec']);ra=float(r['ra'])
 dec+=float(r['pmdec']or 0)*dt/3.6e6
 ra+=float(r['pmra']or 0)*dt/3.6e6/np.cos(np.deg2rad(dec))
 return 3600.*np.array([(ra-sky[0])*np.cos(np.deg2rad(.5*(sky[1]+dec))),dec-sky[1]])
def projected(z,sky,shrink):
 w=precision(z,shrink)
 f=prediction(z,sky)
 a=np.einsum('...i,...i->...',f,f@w)
 b=f@(w@z.delta)
 return a,b
def loss(A,B):return np.maximum(B,0.)**2/np.maximum(A,1.e-12)
def evaluate(blocks,r,shrink,extent):
 axis=np.linspace(-extent,extent,31)if extent else np.array([0.])
 shifts=np.stack(np.meshgrid(axis,axis),axis=-1).reshape(-1,2)
 shifts=shifts[np.linalg.norm(shifts,axis=1)<=extent+.00001]
 all_data=[];per=[]
 for z in blocks:
  level=delta(r,z.tc);center=np.zeros(2)
  f,g=projected(z,center,shrink);a,b=projected(z,level+shifts,shrink)
  all_data.append([f,g,a,b,z.cam.c])
  if not extent and shrink==0:
   shape0=prediction(z,center);shape1=prediction(z,level);pos=z.loc+z.ind@level
   for label,ap in z.cam.ap.items():
    per.append(dict(camp=z.cam.c,cycle=z.j,aperture=label,neighbor=r['source_id'],east=level[0],north=level[1],sep_arcsec=np.linalg.norm(level),
      x_tpf=pos[0],y_tpf=pos[1],flux_transfer=shape1[ap].sum()/shape0[ap].sum(),target_z=g/np.sqrt(f),neighbor_z=b[0]/np.sqrt(a[0])))
 out=[]
 for c in [0]+list(CYCLES):
  subset=[v for v in all_data if c==0 or v[-1]==c]
  F,G,A,B,cam=map(np.asarray,zip(*subset))
  # Compare a common target loss against three alternative models at the
  # neighbor position with increasing freedom in the eclipse amplitude.
  tscore=loss(F.sum(),G.sum());nscore=loss(A.sum(0),B.sum(0))
  campaign=sum(loss(A[cam==v].sum(0),B[cam==v].sum(0))for v in np.unique(cam))
  free=loss(A,B).sum(0)
  best=np.argmax(nscore)
  out.append(dict(camp=c,shrink=shrink,radius_arcsec=extent,nshift=len(shifts),target_score=tscore,
    neighbor_score=nscore[best],offset_e=shifts[best,0],offset_n=shifts[best,1],common_dchi2=tscore-nscore[best],
    free_campaign_dchi2=tscore-max(campaign),free_event_dchi2=tscore-max(free),independent_centers_dchi2=tscore-loss(A,B).max(axis=1).sum()))
 return per,out
def run_neighbor():
 q=catalog();data=collect();[calibrate(z)for z in data]
 r=min((a for a in q if a['source_id']!=TARGET),key=lambda a:np.linalg.norm(delta(a,3300.)))
 assert r['source_id']=='660995879171405952'
 all_rows=[];events=[]
 for sh in [0.,.15,.5]:
  for dist in [0.,.5,1.5]:
   per,out=evaluate(data,r,sh,dist);events.extend(per);all_rows.extend(out)
   print(sh,dist,'min dchi2 (common, separate campaigns, independent events and centroids)',np.round([out[0][k]for k in ['common_dchi2','free_campaign_dchi2','independent_centers_dchi2']],2),flush=True)
 save(BASE/'gaia_neighbor.csv',events);save(BASE/'gaia_exclusion.csv',all_rows)
if __name__=='__main__':run_neighbor()
