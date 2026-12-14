"""Controls and nuisance diagnostics on the same discovery exposure set."""
from discovery import *
from evidence import prepare,observations,measure,mad,residual,LC,shape,estimate_at
from common import flags,blocked
from verify_score import phasebank,quarter,summarize
from predict import posterior
from collections import defaultdict
def compare_prim(k,u,data,mask,disk):
 meta=load(disk/f'{k}.json')
 assert meta['allocation']==H and meta['product']==digest(disk/f'{k}.npz')
 with np.load(disk/f'{k}.npz')as f:arrays={n:f[n]for n in f.files}
 assert sha(b''.join(arrays[n].tobytes()for n in sorted(arrays)))==meta['array_sha256']
 p,e,d=[u[n]for n in ['P','E','d']];m=0
 combined=defaultdict(list);cross=[]
 for z in meta['sources']:
  q=z['q'];j=m+z['selected'];block={name:f[m:j].astype(float)for name,f in arrays.items()};m=j
  t=block['t'];nlo=math.ceil((min(t)-e)/p);nhi=math.floor((max(t)-e)/p)
  for n in range(nlo,nhi+1):
   center=e+p*n;loc=(t-center)/d
   sel=abs(loc)<3.1;xx=loc[sel]
   if len(xx)<9 or sum(xx<-.65)<2 or sum(xx>.65)<2:continue
   h=shape(xx*d,d)
   if np.sum(h)<.48*d/LC:continue
   bad=blocked(k,t[sel],mask)
   cross.append(dict(q=q,n=n,center=center,blocked=int(bad.sum()),blocked_in=int(sum(bad&(h>.02))),inside=int((h>.02).sum())))
   for name in ['p','s','v','x','y','b','r','a']:
    if name not in block:continue
    x=block[name];ss=np.isfinite(x);diff=np.diff(x)
    diff=diff[np.isfinite(diff)&(np.diff(t)<LC*1.07)]
    if len(diff)<90 or not ss[sel].all():continue
    scale=max(mad(diff)/np.sqrt(2.),1.e-10)
    y=np.median(x[sel])-x[sel]
    fit=estimate_at(xx,y,h,scale,2)
    if fit is None:continue
    theta,unc=fit;typical=float(np.nanmedian(x))
    if name in ('p','s','v','a'):
     if typical<=0:continue
     theta*=1.e6/typical;unc*=1.e6/typical
    combined[name].append(dict(q=q,n=n,depth=theta,error=unc))
 def agg(events):
  y=np.array([v['depth']for v in events]);err=np.array([v['error']for v in events])
  w=err**-2
  return dict(depth=float(y@w/w.sum()),unc=float(w.sum()**-.5),z=float(y@w/np.sqrt(w.sum())),positive=int(sum(y>0)),n=len(y))
 byvar={k:agg(events)for k,events in combined.items()}
 return dict(channels=byvar,shared=cross)
def result(k,choice=1,folder=BASE/'stress'):
 p=load(BASE/'primary'/f'{k}.json');u=p['dip'][choice-1]
 data=prepare(k);m=flags(BASE/'cross');x=compare_prim(k,u,data,m,BASE/'derived')
 pred,grid=posterior(u,data)
 curves=list(loaded(k));q=[quarter(*v)for v in curves]
 assert all(item is not None for item in q)
 kinds={}
 for mode in [False,True]:
  b=phasebank(pred,q,mode,3.15,2,2048)
  kinds['posterior'if mode else'point']=dict(psf=summarize(b),sap=summarize(b,1))
 # Compare alternate shorter periods only on events disjoint from the forecast.
 tests=[];p0,e,d=u['P'],u['E'],u['d'];outside=prepare(k,extra=[(p0,e,d*8.)])
 for n in range(2,13):
  for width in [d,max(LC*1.6,d/n**(1./3.))]:
   test=dict(u,P=p0/n,d=width)
   lines=observations(outside,test)
   assert all(abs(residual(z['t'],p0,e))>d*2.6 for z in lines)
   tests.append(dict(n=n,P=p0/n,d=width,**measure(lines)))
 info=dict(KIC=k,choice=choice,search=p['discovery_arrays'],u=u,checks=x,modes=kinds,disjoint=tests,pred={a:b for a,b in pred.items()if a!='sample'})
 path=folder/f'{k}_{choice}_fields.json';path.parent.mkdir(exist_ok=True)
 atomic(path,(json.dumps(info,indent=1,allow_nan=False)+'\n').encode())
 print(k,'Flux PSF SAP raw PSF, centroids and background z',[(n,round(s['z'],2))for n,s in x['channels'].items()],'blocked',sum(t['blocked_in']for t in x['shared']))
 print('Phase priors',[(k,round(r['psf']['z'],2),round(r['sap']['z'],2),r['psf']['p_phase'],round(r['psf']['secondary_z']or 0,2))for k,r in kinds.items()],'aliases',round(max(t.get('safe_z',0)for t in tests),2))
 print('P/E/d/ppm',np.round(pred['mean'],6),'std',np.round(pred['sd'],6),'edge',round(pred['clock_edge_probability'],3),flush=True)
if __name__=='__main__':
 for token in sys.argv[1:]:result(*map(int,token.split(',')))
