"""Discovery-only local timing, duration and depth distribution. No test photometry."""
from phase560 import *
from scipy.special import log_ndtr,logsumexp
from scipy.stats import qmc
from discovery import H
def input_rows(root):
 k,r,u=case()
 assert root.resolve()==BASE.resolve()
 yield '8845205_offset_dip_8',k,u,False
 b=next(x for x in rows(root/'kois.csv')if int(x['kepid'])==k)
 v=dict(P=float(b['koi_period']),E=float(b['koi_time0bk']),d=float(b['koi_duration'])/24.,A=0.,B=0.,j=0,k=0,inner=0.,sign=1)
 yield '8845205_control',k,v,b['kepler_name']
def predict(u,data,key):
 p,e,d,A,B=[u[t]for t in ['P','E','d','A','B']]
 j,k,pin=u['j'],u['k'],u['inner'];sg=u['sign']
 span=data[-1][1][-1]-data[0][1][0]
 # A local posterior proxy, conditional on this alias. No physical mass prior is imposed.
 smooth=k>0 and j==0
 coords=qmc.Sobol(5 if smooth else 4 if k else 2,scramble=False).random_base2(16 if smooth else 16 if k else 11)
 coords=2.*(coords+.5/len(coords))-1.
 periods=p+1.16*d*p/span*coords[:,0];epochs=e+.60*d*coords[:,1]
 aa=A+.54*d*coords[:,2]if k else np.zeros(len(periods))
 bb=B+.54*d*coords[:,3]if k else np.zeros(len(periods))
 # Vary the unobserved perturbation timescale over each grid cell instead of assuming the best grid frequency.
 timescale=np.full(len(periods),pin)
 if smooth:
  boundary={640.:(500.,math.sqrt(640.*1080.)),1080.:(math.sqrt(640.*1080.),math.sqrt(1080.*1760.)),1760.:(math.sqrt(1080.*1760.),2350.)}
  lo,hi=boundary[float(round(pin))]
  timescale=lo*np.exp(.5*(coords[:,4]+1)*math.log(hi/lo))
 ds=d*np.geomspace(.62,1.65,11)
 grid=np.linspace(-4.8,4.8,435)
 uaxis=np.linspace(-4.,4.,1001)
 lookup=[shape(uaxis*d,dd)for dd in ds]
 N=np.zeros((len(ds),len(periods)));I=np.zeros_like(N)
 details=[];baseprofiles=[]
 for z,t,y,ys,sd,*_ in data:
  for n in range(math.floor((t[0]-e)/p)-1,math.ceil((t[-1]-e)/p)+2):
   center=float(times(u,n));x=(t-center)/d;good=abs(x)<max(5.6 if smooth else 4.3,9.*LC/d)
   x=x[good];val=sg*y[good]
   oot=abs(x)>1.43
   if len(x)<13 or (x<-1).sum()<3 or (x>1.).sum()<3 or sum(oot)<7 or sum(abs(x)<.6)<1:continue
   X=np.column_stack([np.ones_like(x),x,x*x]);res=val-X@np.linalg.lstsq(X[oot],val[oot],rcond=None)[0]
   sig=max(.93*sd,mad(res[oot]),3.)
   keep=(abs(res)<5.35*sig)|(abs(x)<1.2)
   if keep.sum()<12:continue
   x=x[keep];X=X[keep];val=val[keep]
   Q=np.linalg.qr(X,mode='reduced')[0];res=val-Q@(Q.T@val)
   new=epochs+periods*n
   if k:
    ph=2.*np.pi*n*(periods*k/timescale-j);new+=aa*np.sin(ph)+bb*np.cos(ph)
   delta=(new-center)/d;assert np.max(abs(delta))<4.8,(key,n,np.max(abs(delta)))
   pn=[];pi=[]
   for ix,tr in enumerate(lookup):
    vals=np.interp(x[None,:]-grid[:,None],uaxis,tr,left=0.,right=0.)
    m=vals-(vals@Q)@Q.T
    num=(m@res)/sig**2;inv=np.sum(m*m,axis=1)/sig**2
    N[ix]+=np.interp(delta,grid,num);I[ix]+=np.interp(delta,grid,inv)
    pn.append(num);pi.append(inv)
   baseprofiles.append((np.array(pn),np.array(pi)))
   details.append(dict(q=z['q'],n=n,time=center,used=len(x),noise=sig,rejected=int(sum(~keep))))
 assert len(details)>=2 and I.min()>0
 zz=N/np.sqrt(I);depth=N/I;se=1./np.sqrt(I)
 logw=(.5*zz**2+log_ndtr(zz)-.5*np.log(I))/1.5
 if k:
  logw-=.5*(aa*aa+bb*bb)/(.92*d)**2
 weights=np.exp(logw-logsumexp(logw));weights/=weights.sum()
 column=weights.sum(axis=0);row=weights.sum(axis=1)
 mean=np.array([column@periods,column@epochs,row@ds,np.sum(weights*depth),column@aa,column@bb])
 values=[periods[None,:],epochs[None,:],ds[:,None],depth,aa[None,:],bb[None,:]]
 cov=np.array([[np.sum(weights*(values[i]-mean[i])*(values[m]-mean[m]))for m in range(6)]for i in range(6)])
 cov[3,3]+=1.5*np.sum(weights*se*se)
 pts=np.searchsorted(np.cumsum(weights.ravel()),(.5+np.arange(385))/385.);ind,x=np.unravel_index(pts,weights.shape)
 sample=np.column_stack([periods[x],epochs[x],ds[ind],aa[x],bb[x],timescale[x]])
 best=np.unravel_index(np.argmax(logw),zz.shape);ih,ip=best;samplemode=[float(arr[ih if arr.shape[0]>1 else 0,ip if arr.shape[1]>1 else 0])for arr in values]
 for item,(ns,prec)in zip(details,baseprofiles):
  n=item['n'];new=epochs[ip]+periods[ip]*n
  if k:
   phase=2.*np.pi*n*(periods[ip]*k/timescale[ip]-j);new+=aa[ip]*np.sin(phase)+bb[ip]*np.cos(phase)
  shift=(new-item['time'])/d
  sig=np.interp(shift,grid,ns[ih]);inf=np.interp(shift,grid,prec[ih])
  item.update(best_snr=float(sig/np.sqrt(max(1.e-30,inf))),without=float((N[best]-sig)/np.sqrt(max(1.e-30,I[best]-inf))),best_shift_h=float(shift*d*24))
 return dict(key=key,tau_marginalized=bool(smooth),tau_summary=np.quantile(sample[:,5],[.025,.50,.975]).tolist(),nominal=[p,e,d],offsets=[A,B],resonance=[j,k,pin],sign=sg,sample=sample.tolist(),depth_conditional=np.column_stack((depth[ind,x],np.sqrt(1.5)*se[ind,x])).tolist(),mean=mean.tolist(),sd=np.sqrt(np.diag(cov)).tolist(),cov=cov.tolist(),mode=samplemode,max_z=float(zz.max()),mode_z=float(zz[best]),effective=1./float(np.sum(weights**2)),edge=float(column[np.any(abs(coords)>.96,axis=1)].sum()),width_edge=float(row[0]+row[-1]),events=details)
def clock_t(obj,n,samples=False):
 p,e,d=obj['nominal'];A,B=obj['offsets'];j,k,pin=obj['resonance']
 if samples:p,e,d,A,B,pin=np.array(obj['sample']).T
 center=e+p*n
 if k:
  phase=2.*np.pi*n*(p*k/pin-j);center+=A*np.sin(phase)+B*np.cos(phase)
 return center
def run(root):
 clocks=root/'clock';clocks.mkdir(exist_ok=True)
 for key,k,u,skip in input_rows(root):
  t=prepare(k,root/'derived',unmask=skip)
  p=predict(u,t,key);p.update(allocation=H,KIC=k,skip=skip,jitter_minutes=2. if skip else 30.)
  fp=clocks/(key+'.json');fp.write_text(json.dumps(p,sort_keys=True,indent=1,allow_nan=False)+'\n')
  print(key,'profile',round(p['max_z'],2),'ESS',round(p['effective']),'edge',round(p['edge'],3),'width edge',round(p['width_edge'],2),'sd epoch h',round(24*p['sd'][1],3),'dP',round(p['sd'][0],6),flush=True)
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
