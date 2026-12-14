"""Build an empirical joint ephemeris/width distribution from discovery only."""
from filtering import *
from discovery import allocation,sha,load,digest,atomic,H
from scipy.special import log_ndtr,logsumexp
import csv,os,io,json,gzip,sys
def posterior(u,series):
 p,e,d=map(float,[u['P'],u['E'],u['d']])
 span=series[-1][1][-1]-series[0][1][0]
 grid=np.stack(np.meshgrid(p+np.linspace(-1.05,1.05,25)*p*d/span,e+np.linspace(-.50,.50,21)*d,d*np.geomspace(.62,1.55,9),indexing='ij'),axis=-1).reshape(-1,3)
 # A common set of observations and weights for every ephemeris hypothesis.
 N=np.zeros(len(grid));I=np.zeros(len(grid));events=[]
 xgrid=np.linspace(-2.,2.,801)
 shapegrid={a:shape(xgrid*d,a)for a in np.unique(grid[:,2])}
 for m,t,y,s,sd,*_ in series:
  for n in range(int(np.ceil((t[0]-e)/p)),int(np.floor((t[-1]-e)/p))+1):
   x=(t-(e+n*p))/d;ok=abs(x)<3.7
   x=x[ok];f=y[ok];oot=abs(x)>1.1
   if len(x)<11 or (x< -1.).sum()<3 or (x>1.).sum()<3 or (abs(x)<.55).sum()<2:continue
   X=np.column_stack([np.ones(len(x)),x,x*x])
   err=f-X@np.linalg.lstsq(X[oot],f[oot],rcond=None)[0]
   noise=max(.92*sd,mad(err[oot]))
   good=(abs(err)<5.5*noise)|~oot
   if sum(good)<10:continue
   Q=np.linalg.qr(X[good],mode='reduced')[0];target=f[good]-Q@(Q.T@f[good])
   for dur,B in shapegrid.items():
    ids=grid[:,2]==dur
    offset=(grid[ids,1]-e+n*(grid[ids,0]-p))/d
    b=np.interp(x[None,good]-offset[:,None],xgrid,B,left=0.,right=0.)
    template=b-(b@Q)@Q.T
    N[ids]+=(template@target)/noise**2
    I[ids]+=np.einsum('ij,ij->i',template,template)/noise**2
   events.append(dict(n=n,q=m['q'],noise=noise,samples=int(sum(good))))
 assert np.min(I)>0 and len(events)>=3
 score=N/np.sqrt(I);dep=N/I;err=1./np.sqrt(I)
 # Positive depth, uniform prior locally. A tempered likelihood limits overconfidence.
 logw=(score**2*.5+log_ndtr(score)-.5*np.log(I))/1.35
 w=np.exp(logw-logsumexp(logw));w/=w.sum()
 par=np.column_stack((grid,dep));mean=w@par
 cov=((par-mean).T*w)@(par-mean);cov[3,3]+=w@(err*err)*1.35
 med=np.cumsum(w);idx=np.searchsorted(med,(.5+np.arange(513))/513.)
 posterior=grid[idx].tolist()
 edge=((abs((grid[:,0]-p)/(p*d/span))>.97)|(abs(grid[:,1]-e)>.47*d))
 return dict(grid_shape=[25,21,9],fitted=events,nominal=[p,e,d],mean=mean.tolist(),covariance=cov.tolist(),sd=np.sqrt(np.diag(cov)).tolist(),temperature=1.35,max_z=float(np.max(score)),clock_edge_probability=float(w@edge),sample=posterior),np.column_stack([grid,dep,err,score,w])
def build(k,choice,output=None,disk=None):
 r,f=allocation();row=r[k];test=list(map(int,row['test'].split()))
 u=load(BASE/'primary'/f'{k}.json')['dip'][choice-1]
 s=prepare(k,disk)
 pred,grid=posterior(u,s)
 p,e,d=pred['nominal'];samples=np.array(pred['sample'])
 keys=[]
 with gzip.open(BASE/'roles.csv.gz','rt')as stream:
  for rec in csv.DictReader(stream):
   if int(rec['KIC'])==k and rec['role']=='test':keys.append(rec)
 assert set(test)=={int(v['quarter'])for v in keys}
 tr=load((disk or BASE/'derived')/f'{k}.json')
 obj=dict(KIC=k,allocation=H,designation='discovery timing trial only',choice=choice,trial=u,training_digest=tr['array_sha256'],training_sources={m['q']:m['sha256']for m in tr['sources']},prediction=pred,test=keys)
 dates=[]
 for n in range(int(np.floor((110.-e)/p)),int(np.ceil((1620.-e)/p))+1):
  z=samples[:,1]+samples[:,0]*n
  dates.append(dict(n=n,nominal_bkjd=e+p*n,mean_bkjd=np.mean(z),sd_minutes=np.std(z)*1440.,q025_bkjd=np.quantile(z,.025),q975_bkjd=np.quantile(z,.975)))
 attr=output or BASE/'forecast'/str(k);attr.mkdir(parents=True,exist_ok=True)
 if (attr/'lock.json').is_file():raise RuntimeError('already sealed')
 (attr/'prediction.json').write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n')
 out=io.StringIO();wr=csv.DictWriter(out,fieldnames=list(dates[0]));wr.writeheader();wr.writerows(dates)
 (attr/'events.csv').write_text(out.getvalue())
 out=io.StringIO();np.savetxt(out,grid,fmt='%.15g',delimiter=',',header='P,E,d,depth,error,z,weight',comments='')
 (attr/'grid.csv.gz').write_bytes(gzip.compress(out.getvalue().encode(),mtime=0))
 print(k,'mean',np.round(pred['mean'],7),'sd',np.round(pred['sd'],7),'max_z',round(pred['max_z'],3),'clock boundary',round(pred['clock_edge_probability'],5),'epochs',len(pred['fitted']),'test',test,flush=True)
if __name__=='__main__':
 for arg in sys.argv[1:]:
  k,i=map(int,arg.split(','));build(k,i)
