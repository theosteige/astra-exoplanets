"""Stress the nearest-neighbor test with nonnegative broadened PRFs."""
from neighbor_211904757 import *
from scipy.ndimage import gaussian_filter
@lru_cache()
def blurred(c,sigma):
 # Replace all signed wing values by zero before Gaussian blurring.
 arr=np.maximum(0.,field(c)[0])
 if sigma:arr=gaussian_filter(arr,sigma/.020,mode='constant',truncate=4.)
 return arr/(arr.sum()*.020**2)
def predict_positive(z,sky,sigma):
 a=z.cam;pos=z.loc+np.asarray(sky)@z.ind.T
 arr=blurred(a.c,sigma)
 coord=(a.grid-pos[...,None,:])*50.+(arr.shape[0]-1.)*.5
 pts=np.moveaxis(coord[...,::-1],-1,0)
 return map_coordinates(arr,pts,order=1,mode='constant',prefilter=False)
def test(data,r,sigma,shrink):
 # Permit every event its own source-position error and its own deficit,
 # completely independently of the Gaia neighbor's catalog brightness.
 u=np.arange(-15,16)*.10
 test=np.stack(np.meshgrid(u,u),axis=-1).reshape(-1,2)
 shifts=test[np.linalg.norm(test,axis=1)<=1.5000001]
 T1=T2=S=0.;N=0.
 rows=[]
 for z in data:
  w=precision(z,shrink)
  target=predict_positive(z,[0.,0.],sigma);norm=z.tot/target.sum();target=target*norm
  ng=predict_positive(z,shifts+delta(r,z.tc),sigma)*norm
  ar=target@w@target;br=target@w@z.delta
  a=np.einsum('ij,ij->i',ng,ng@w);b=ng@(w@z.delta)
  T1+=ar;T2+=br;N+=loss(a,b).max()
  offset=shifts[np.argmax(loss(a,b))]
  for label,ap in z.cam.ap.items():
   transfer=ng[:,ap].sum(1)/target[ap].sum()
   rows.append(dict(sigma_pix=sigma,shrink=shrink,camp=z.cam.c,cycle=z.j,aperture=label,transfer_zero=transfer[np.linalg.norm(shifts,axis=1).argmin()],transfer_max=transfer.max(),
     dchi2_neighbor=loss(a,b).max(),offset_E=offset[0],offset_N=offset[1]))
 return rows,dict(sigma_pix=sigma,shrink=shrink,target=loss(T1,T2),neighbor=N,delta=loss(T1,T2)-N)
def main():
 r=next(q for q in catalog()if q['source_id']=='660995879171405952')
 data=collect();[calibrate(z)for z in data]
 details=[];summary=[]
 for sigma in [0.,.10,.25,.40]:
  for sh in [0.,.15,.50]:
   v,q=test(data,r,sigma,sh);details.extend(v);summary.append(q)
   tr=[u for u in v if u['aperture']=='pipeline']
   print('sigma',sigma,'shrinkage',sh,'delta',round(q['delta'],2),'maximum default-aperture leakage',round(max(u['transfer_zero']for u in tr),5),round(max(u['transfer_max']for u in tr),5),flush=True)
 save(BASE/'positive_wings.csv',details);save(BASE/'positive_exclusion.csv',summary)
if __name__=='__main__':main()
