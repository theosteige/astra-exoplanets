"""Use four-season MORC corners to identify projected contamination from bright neighbors.

Approximate local affine Jacobian only. Physical disjointness is taken from the actual guard
headers. Header pixel rectangles and nominal celestial coordinates are cross-checked in each roll.
"""
from freeze_headers import *
import numpy as np
from detector import sky,wings
def law(x,dc,r):
 p=np.radians(np.asarray(x)-r)
 d=np.radians(dc)
 # Tangent-plane Jacobian from arcsec on sky to pixels.
 return np.column_stack([p[:,0]*np.cos(d),p[:,1]])*206264.806247
def locate(tab,a,module,output,season):
 u=tab[(tab[:,0]==module)&(tab[:,1]==output)]
 assert u.shape[0]==5
 zero=np.array([float(a['ra']),float(a['dec'])])
 sep=[(np.linalg.norm(law(u[:,4+2*n:6+2*n],zero[1],zero)[2,:]),n)for n in range(4)]
 d,choice=min(sep)
 assert d<4000.
 z=law(u[:,4+2*choice:6+2*choice],zero[1],zero);z=np.column_stack([z,np.ones(len(z))])
 m,_,_,_=np.linalg.lstsq(z,u[:,[3,2]],rcond=None)
 # Sanity-check plate scale and condition near every comparison pair.
 sv=np.linalg.svd(m[:2],compute_uv=False);assert np.min(sv)>.21 and np.max(sv)<.29
 return choice,m
def survey(partial=False):
 u=np.loadtxt(D/'static/corners.txt',skiprows=4)
 assert u.shape[0]==420
 data=rows(D/'orientations.csv')
 cones=load(D/'cones.json');obs=[];statuses=[]
 for v in data:
  k=v['KIC'];j=v['peer'];q=int(v['q']);year=2009.38+.244*(q-1)
  a=cones[k][0];b=cones[j][0]
  module=int(v['module']);output=(int(v['channel'])-1)%4+1;season=int(v['season'])
  choice,m=locate(u,a,module,output,season)
  assert choice==(season+1)%4
  dx,dy=np.asarray(sky(a,b,year))@m[:2]
  dc=float(v['dx'])-dx;dr=float(v['dy'])-dy
  own=[]
  for z in cones[k][1:]:
   if float(z['phot_g_mean_mag'])>=12. or z['source_id']==b['source_id']:continue
   x,y=sky(a,z,year);dd=np.hypot(x,y);col,row=np.asarray([x,y])@m[:2]
   delta=float(a['phot_g_mean_mag'])-float(z['phot_g_mean_mag'])
   ppm,stress=wings(dd,delta)
   own.append(dict(KIC=k,q=q,id=z['source_id'],G=z['phot_g_mean_mag'],class4=z['phot_variable_best_class'],separation=round(dd,3),col_offset=round(col,4),row_offset=round(row,4),aligned=int(abs(col)<=10.),core=int(abs(col)<=(.5*int(v['w'])+1.5)),nominal_ppm=round(ppm,3),stress_ppm=round(stress,3)))
  obs.extend(own)
  statuses.append(dict(KIC=k,q=q,season=season,corner_index=choice,dx=round(dx,4),dy=round(dy,4),center_dx=round(dc,4),center_dy=round(dr,4),peer_col=int(abs(dx)<=10.),peer_core=int(abs(dx)<=(.5*int(v['w'])+1.5)),bright_count=len(own),bright_aligned=sum(x['aligned']for x in own),bright_core=sum(x['core']for x in own)))
 print('season checks',Counter((v['season'],v['corner_index'])for v in statuses))
 print('center mismatch limits',max(abs(v['center_dx'])for v in statuses),max(abs(v['center_dy'])for v in statuses))
 print('flags',dict((k,sum(v[k]for v in statuses))for k in ['peer_col','peer_core','bright_aligned','bright_core']))
 if not partial:
  table(D/'projected.csv',statuses);table(D/'bright.csv',obs)
 return statuses,obs
if __name__=='__main__':survey(sys.argv[1:]==['partial'])
