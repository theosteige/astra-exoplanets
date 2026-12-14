"""Density implied by the spent discovery transits of Kepler-1792 b, circular orbits only.
This sensitivity check is independent of the outer-signal test algorithm.
"""
from discovery import BASE as D,loaded,load
from freeze import read
import numpy as np, json,sys
from scipy.special import log_ndtr,logsumexp
K=3967326
o=next(v for v in read(D/'kois.csv')if v['kepoi_name']=='K02084.01')
assert int(o['kepid'])==K
P,E=map(float,[o['koi_period'],o['koi_time0bk']])
DT=.02043359821692
N=125
SHIFT=12
TIME=np.arange(-N-SHIFT,N+SHIFT+1)/1440.
RHO=np.geomspace(.32,7.,155)
B=(np.arange(61)+.5)/61*.985
def mad(x):return np.median(abs(x-np.median(x)))*1.482602
def binned(src):
 sums=np.zeros((2*N+1,2));epochs=[]
 for z,t,s,p in loaded(K):
  assert z['q']in (4,5,8,11,12,13,15)
  y=p if src=='pdc'else s
  for n in range(int(np.ceil((t.min()-E)/P)),int(np.floor((t.max()-E)/P))+1):
   x=t-(E+n*P)
   ok=abs(x)<.39
   x=x[ok];l=y[ok]
   ext=abs(x)>.09
   if min(sum(x<-.09),sum(x>.09))<7 or sum(~ext)<6:continue
   base=np.polynomial.polynomial.polyfit(x[ext],l[ext],2)
   depth=1.e6*(1.-l/np.polynomial.polynomial.polyval(x,base))
   std=max(120.,mad(depth[ext]),mad(np.diff(depth[ext]))/2**.5)
   convert=z['CROWDSAP']if src=='sap'else 1.
   depth/=convert;std/=convert
   bins=np.rint(1440.*x).astype(int)+N;inner=(bins>=0)&(bins<=2*N)
   for idx,val in zip(bins[inner],depth[inner]):
    sums[idx,0]+=val/std**2
    sums[idx,1]+=1/std**2
   epochs.append([z['q'],n,int(inner.sum()),float(std)])
 return sums,epochs
def evaluated():
 # For each trial density and inclination integrate a small opaque disk. The flat-edge
 # approximation is applied only at partial overlap. Profile over positive amplitude.
 obs={src:binned(src)for src in ['pdc','sap']}
 node=(np.arange(15)+.5)/15.-.5
 phase=np.sin(2.*np.pi*(TIME[None,:,None]+node[None,None,:]*DT)/P)**2
 s=lambda a: np.lib.stride_tricks.sliding_window_view(np.pad(a,2*SHIFT),len(TIME))
 weights=np.concatenate([np.r_[s(bins[:,0]),s(bins[:,1])]for bins,ep in obs.values()],axis=0)
 coeff=[(.45,.23),(.65,.08)]
 output=np.zeros((len(RHO),len(coeff),2,len(B),1+2*SHIFT,2))
 k=.0296
 for i,rho in enumerate(RHO):
  a=(6.67430e-11*rho*1e3*(P*86400.)**2/(3.*np.pi))**(1./3.)
  z2=B[:,None,None]**2*(1.-phase)+a*a*phase
  x=np.clip((1.-np.sqrt(z2))/k,-1.,1.)
  occult=(np.arccos(-x)+x*np.sqrt(1.-x*x))/np.pi
  u=1.-np.sqrt(np.maximum(0.,1.-z2))
  for j,(c1,c2) in enumerate(coeff):
   grid=(occult*(1.-c1*u-c2*u*u)).mean(axis=2)
   for n in range(2):
    w=weights.reshape(2,2,1+2*SHIFT,-1)[n]
    amp=grid@w[0].T; info=(grid**2)@w[1].T
    output[i,j,n,:,:,0]=amp/np.sqrt(info)
    output[i,j,n,:,:,1]=info
 ans=dict(P=P,E=E,q=[4,5,8,11,12,13,15],method='circular small-disk finite cadence, log-uniform density .32-7 g/cc, b uniform [0,.985], free positive depth, epoch ±12 min, training only',epochs={src:v for src,(a,v)in obs.items()},models=[])
 for j,(c1,c2)in enumerate(coeff):
  for n,src in enumerate(obs):
   y=output[:,j,n,:,:,0];w=output[:,j,n,:,:,1]
   for T in [1.,2.5]:
    logp=y*y/(2.*T)+log_ndtr(y/T**.5)-.5*np.log(w)
    prob=np.exp(logp-logsumexp(logp));marg=prob.sum(axis=(1,2))
    q=lambda prob,v:np.interp([.025,.16,.50,.84,.975],np.cumsum(prob)-.5*prob,v).tolist()
    zmax=y.max(axis=(1,2))
    m=dict(src=src,ld=[c1,c2],temperature=T,rho=q(marg,RHO),b=q(prob.sum(axis=(0,2)),B),shift_bin=q(prob.sum(axis=(0,1)),np.arange(-SHIFT,SHIFT+1)),z=float(y.max()),profile_best_rho=float(RHO[zmax.argmax()]))
    # Restricted circular alternatives. Not model probabilities.
    m['profile_delta_chi2']={key:float(np.interp(1.408*mass/rad**3,RHO,(y.max()**2-zmax**2)/T))for key,(mass,rad)in dict(legacy=(.99,1.12),dr25=(.878,1.005),berger=(.748,.715),gsp=(.7999,.744),flame=(.82350,.73941)).items()}
    ans['models'].append(m)
 return ans
if __name__=='__main__':
 out=evaluated()
 for row in out['models']:print(row)
 if len(sys.argv)>1:
  assert sys.argv[1]=='write'
  with (D/'inner.json').open('x')as f:json.dump(out,f,indent=1,allow_nan=False)
