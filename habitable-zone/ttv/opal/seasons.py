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
def reduce(root=D):
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  u=np.loadtxt(io.BytesIO(z.read('static/corners.txt')),skiprows=4)
 assert u.shape==(420,14)
 cones=load(root/'cones.json');out=[];bright=[]
 for v in rows(root/'geometry.csv'):
  k,j=v['KIC'],v['peer'];q=int(v['q']);year=2009.38+.244*(q-1)
  a=cones[k][0];season=int(v['season']);choice,m=locate(u,a,int(v['module']),int(v['output']),season)
  assert choice==(season+1)%4
  gaia=dict(a,pmra=0.,pmdec=0.);pm=np.asarray(sky(gaia,a,year))
  tx,ty=m[-1]+pm@m[:2]
  resX,resY=tx-float(v['cx']),ty-float(v['cy']);reject=[]
  if max(abs(resX),abs(resY))>=4.:reject.append('astrometry')
  dx=dy=offset=''
  if j:
   b=cones[j][0];shift=np.asarray(sky(a,b,year))@m[:2]
   dx,dy=np.round(shift,4)
   if int(v['same']):
    offset=round(float(np.max(np.abs(shift-[float(v['dx']),float(v['dy'])]))),4)
    if offset>=2.5:reject.append('motion')
    if float(v['edge'])<8.:reject.append('gap')
    if float(v['col_gap'])<=10.:reject.append('column')
   elif int(v['cross']):reject.append('crosstalk')
   if abs(shift[0])<=10.:reject.append('projected')
  for z in cones[k][1:]:
   if float(z['phot_g_mean_mag'])>=12. or (j and z['source_id']==cones[j][0]['source_id']):continue
   x,y=sky(a,z,year);dd=np.hypot(x,y);col,row=np.asarray([x,y])@m[:2]
   delta=float(a['phot_g_mean_mag'])-float(z['phot_g_mean_mag'])
   ppm,stress=wings(dd,delta)
   bright.append(dict(KIC=k,q=q,id=z['source_id'],G=z['phot_g_mean_mag'],class4=z['phot_variable_best_class'],separation=round(dd,3),col_offset=round(col,4),row_offset=round(row,4),aligned=int(abs(col)<=10.),core=int(abs(col)<=(.5*int(v['width'])+1.5)),nominal_ppm=round(ppm,3),stress_ppm=round(stress,3)))
   if abs(col)<=10.:reject.append('bright')
  out.append(dict(KIC=k,q=q,season=season,choice=choice,deltaX=round(float(resX),3),deltaY=round(float(resY),3),peer_dx=dx,peer_dy=dy,peer_error=offset,reject=' '.join(reject)))
 return out,bright
if __name__=='__main__':
 a,b=reduce()
 for t in a:print(' '.join(map(str,t.values())))
 for t in b:print('G<12',t['KIC'],t['q'],t['G'],t['col_offset'],t['aligned'])
 if sys.argv[1:]==['record']:
  table(D/'seasons.csv',a);table(D/'bright.csv',b)
