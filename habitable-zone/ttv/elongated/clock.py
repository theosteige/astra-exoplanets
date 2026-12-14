"""Discovery-only timing posterior. Alias models are tracked separately, with no held data."""
from filtering import *
from discovery import load,digest,H,allocation
from scipy.special import log_ndtr,logsumexp
import os,json,sys,gzip,io
from design import rows
def posterior(u,data):
 p,e,d=[float(u[k])for k in ('P','E','d')]
 span=data[-1][1][-1]-data[0][1][0]
 paxis=p+np.linspace(-1.3,1.3,41)*d*p/span
 eaxis=e+np.linspace(-.73,.73,33)*d
 daxis=d*np.geomspace(.58,1.74,13)
 grid=np.stack(np.meshgrid(paxis,eaxis,daxis,indexing='ij'),axis=-1).reshape(-1,3)
 xgrid=np.linspace(-2.5,2.5,901)
 traces={w:shape(xgrid*d,w)for w in daxis}
 # Use a common mask and local variance across all clocks, avoiding an amplitude
 # preference from candidate-dependent rejection. Project the template as well.
 N=np.zeros(len(grid));I=N.copy()
 events=[];profiles=[]
 for z,t,y,ys,sd,*_ in data:
  for n in range(int(np.ceil((t[0]-e)/p)),int(np.floor((t[-1]-e)/p))+1):
   width=max(4.0*d,8.5*LC)
   x=(t-(e+p*n))/d;good=abs(x)<width/d
   x=x[good];val=y[good]
   oot=abs(x)>1.32
   if len(x)<12 or (x<-1.).sum()<3 or (x>1.).sum()<3 or sum(oot)<7 or sum(abs(x)<.6)<1:continue
   design=np.column_stack((np.ones(len(x)),x,x*x))
   flat=val-design@np.linalg.lstsq(design[oot],val[oot],rcond=None)[0]
   scatter=mad(flat[oot]);noise=max(.95*sd,scatter)
   keep=(abs(flat)<5.5*noise)|~oot
   if sum(keep)<11:continue
   Q=np.linalg.qr(design[keep],mode='reduced')[0]
   f=val[keep]-Q@(Q.T@val[keep])
   yp=np.zeros_like(N);ip=np.zeros_like(N)
   for h,fine in traces.items():
    ids=grid[:,2]==h
    offset=(grid[ids,1]-e+n*(grid[ids,0]-p))/d
    m=np.interp(x[None,keep]-offset[:,None],xgrid,fine,left=0.,right=0.)
    template=m-(m@Q)@Q.T
    yp[ids]=(template@f)/noise**2
    ip[ids]=np.einsum('ij,ij->i',template,template)/noise**2
   N+=yp;I+=ip
   events.append(dict(n=n,q=z['q'],noise=noise,points=int(sum(keep)),removed=int(sum(~keep))))
   profiles.append((yp,ip))
 assert np.min(I)>0 and len(events)>=2
 depth=N/I;se=I**-.5;z=depth/se
 # Truncated local nonnegative depth, broad duration prior uniform in log width.
 # Power tempering only approximates correlated noise and search selection.
 logw=(z**2*.5+log_ndtr(z)-.5*np.log(I))/1.5
 weights=np.exp(logw-logsumexp(logw));weights/=weights.sum()
 par=np.column_stack([grid,depth]);mean=weights@par;cov=((par-mean).T*weights)@(par-mean)
 cov[3,3]+=1.5*weights@(se**2)
 sample=grid[np.searchsorted(np.cumsum(weights),(.5+np.arange(513))/513.)]
 edge=(abs((grid[:,0]-p)*span/(p*d))>1.19)|(abs((grid[:,1]-e)/d)>.67)
 endwidth=(grid[:,2]==daxis.min())|(grid[:,2]==daxis.max())
 # Report depth, odd/even, quarter and leave-one-event checks at the selected mode.
 j=int(np.argmax(z))
 for a,(yp,ip)in zip(events,profiles):
  a.update(signal=float(yp[j]/np.sqrt(max(ip[j],1e-25))),weight=float(ip[j]),depth=float(yp[j]/max(ip[j],1e-25)),without=float((N[j]-yp[j])/np.sqrt(max(I[j]-ip[j],1e-25))))
 def sub(t):
  ix=[i for i,r in enumerate(events)if t(r)]
  w=sum(profiles[i][1][j]for i in ix);u=sum(profiles[i][0][j]for i in ix)
  return dict(n=len(ix),z=u/np.sqrt(w),depth=u/w,err=1./np.sqrt(w))if w>0 else dict(n=0)
 parity={'odd':sub(lambda q:q['n']%2==1),'even':sub(lambda q:q['n']%2==0)}
 quarters={str(a):sub(lambda r:r['q']==a)for a in sorted(set(t['q']for t in events))}
 return dict(nominal=grid[j].tolist(),mean=mean.tolist(),covariance=cov.tolist(),sd=np.sqrt(np.diag(cov)).tolist(),clock_edge_probability=float(weights@edge),width_edge_probability=float(weights@endwidth),max_z=float(z[j]),mode_depth=float(depth[j]),temperature=1.5,events=events,quarters=quarters,parity=parity,sample=sample.tolist()),np.column_stack([grid,depth,se,z,weights])
def build(k,j,root,write_grid=False):
 assert j!=0
 u=load(root/f'scan/{k}.json')['dip'if j>0 else'bright'][abs(j)-1]
 assert int(u['sign'])==(1 if j>0 else -1)
 s=prepare(k,root/'derived')
 if j<0:s=[(t,x,-y,-ys,*others)for t,x,y,ys,*others in s]
 pred,grid=posterior(u,s)
 p,e,d=pred['nominal'];sample=np.array(pred['sample'])
 v=allocation()[0][k]
 x=load(root/f'derived/{k}.json')
 o=dict(KIC=k,choice=j,allocation=H,discovery_sources={str(w['q']):w['sha256']for w in x['sources']},array_sha256=x['array_sha256'],trial=u,prediction=pred)
 dates=[];test=[];windows={int(q['q']):(float(q['start']),float(q['end']))for q in rows(BASE/'calendar.csv')}
 with gzip.open(BASE/'roles.csv.gz','rt')as f:
  for a in csv.DictReader(f):
   if int(a['KIC'])==k and a['role']=='test':test.append(a)
 assert {r['quarter']for r in test}==set(v['test'].split())
 for a in test:
  q=int(a['quarter']);start,end=windows[q]
  for n in range(int(np.ceil((start-e-2.*d)/p)),int(np.floor((end-e+2.*d)/p))+1):
   t=sample[:,1]+sample[:,0]*n
   dates.append(dict(q=q,n=n,nominal_bkjd=e+p*n,mean_bkjd=np.mean(t),sd_minutes=np.std(t)*1440.,q025_bkjd=np.quantile(t,.025),q975_bkjd=np.quantile(t,.975)))
 o.update(test=test,possible=dates)
 folder=root/'clock'/f'{k}_{j}';folder.mkdir(exist_ok=True,parents=True)
 out=folder/'prediction.json';b=(json.dumps(o,indent=1,allow_nan=False)+'\n').encode()
 if out.exists():assert out.read_bytes()==b
 else:out.write_bytes(b)
 if write_grid:
  g=io.StringIO();np.savetxt(g,grid,fmt='%.15g',delimiter=',',header='P,E,d,depth,error,z,weight',comments='');dest=folder/'grid.csv.gz'
  b=gzip.compress(g.getvalue().encode(),mtime=0)
  if dest.exists():assert dest.read_bytes()==b
  else:dest.write_bytes(b)
 print(k,j,'mean',np.round(pred['mean'],7),'sd',np.round(pred['sd'],7),'max_z',round(pred['max_z'],3),'boundary',round(pred['clock_edge_probability'],4),round(pred['width_edge_probability'],4),'events',len(pred['events']),'nominal test windows',len(dates),flush=True)
if __name__=='__main__':
 for a in sys.argv[1:]:
  k,j=map(int,a.split(','));build(k,j,Path(os.environ.get('ELONGATED_ROOT',str(BASE))),write_grid=True)
