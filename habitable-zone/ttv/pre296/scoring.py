"""Immutable Kepler-296 verification scorer, not a fit or a search in timing data."""
from pathlib import Path
import csv,io,json,hashlib,math
import numpy as np
HERE=Path(__file__).resolve().parent
def load(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
F=load(HERE/'prediction.json');M=F['models'];S=F['rows'];A=np.array([s['anchor']for s in S])
ID=[(s['koi'],s['N'])for s in S]
W=np.array([int(s['koi']=='1422.04')for s in S]);N=np.array([s['N']for s in S])
FLOOR=np.array([s['floor']for s in S])
MAIN=['a44','a49'];NULL=['known','linear'];MIR=['mirror44','mirror49']
def read_rows(raw,koi):
 assert '#ERROR'not in raw and 'J/ApJS/225/9/table3'in raw
 lines=[line for line in raw.splitlines()if line.strip()and not line.startswith('#')]
 if not lines:return []
 table=list(csv.reader(lines,delimiter='\t'))
 assert table[0]==['KOI','N','tn','O-C','e_O-C','f_O-C','Out','Over']
 rows=[]
 for fields in table[3:]:
  v=[u.strip()for u in fields]
  assert len(v)==8
  k=f'{float(v[0]):.2f}';n=int(v[1]);t=float(v[2])
  assert k==koi and (k,n)in ID and 1115.<t<1522.
  i=ID.index((k,n));assert abs(t-S[i]['extrapolated_tn'])<.001
  rows.append(dict(index=i,koi=k,N=n,tn=t,observed=t+float(v[3])/1440.,uncertainty=float(v[4]),flag=v[5],out=int(v[6]),over=int(v[7])))
 assert len({v['index']for v in rows})==len(rows)
 return rows
def masks(rows):
 y=np.full(len(S),np.nan);err=y.copy(); ok=np.zeros(len(S),bool);clean=ok.copy();quality=ok.copy()
 for r in rows:
  i=r['index'];assert not np.isfinite(y[i])
  y[i]=1440*(r['observed']-A[i]);err[i]=r['uncertainty']
  good=np.isfinite(y[i])and np.isfinite(err[i])and 0<err[i]<=120 and r['over']==0 and not r['flag']
  ok[i]=good;quality[i]=good and not(r['out']&57);clean[i]=good and r['out']==0
 return y,err,dict(primary=quality,clean=clean,wide=ok)
def basis(sel,remove):
 n=sum(sel);keep=np.eye(n)
 if remove:
  x=np.column_stack([((W==j)*v)[sel]for j in (0,1)for v in (np.ones(len(S)),N-27.)])
  u=np.linalg.svd(x,full_matrices=True)[0]
  keep=u[:,np.linalg.matrix_rank(x):].T
 return keep
def modelset(sel,err,scale=1.,remove=False,only=None):
 B=basis(sel,remove);r2=(np.maximum(err[sel],FLOOR[sel])**2+8.**2)*scale**2
 models={}
 for name,flavors in M.items():
  mix=[]
  for key,v in flavors.items():
   if only and key!=only:continue
   mu=np.asarray(v['mean'])[sel]
   c=np.asarray(v['cov'])[sel][:,sel]+np.diag(r2)
   L=np.linalg.cholesky(B@c@B.T)
   mix.append((B@mu,L,np.linalg.inv(L),-np.log(np.diag(L)).sum()-.5*len(L)*np.log(2*np.pi)))
  models[name]=mix
 return B,models
def llh(models,X):
 scores={}
 for name,mix in models.items():
  items=np.array([c-.5*np.sum(((X-mu)@U.T)**2,axis=1)for mu,L,U,c in mix])
  scores[name]=np.logaddexp.reduce(items,axis=0)-np.log(len(mix))
 return scores
def simulation(mod,gain,n=32768):
 # Discovery parameter uncertainty and test measurement uncertainty are both included.
 rng=np.random.default_rng(11497958);p={}
 for label in NULL:
  fam=mod[label];count=0;mx=-np.inf
  for mu,L,U,c in fam:
   for j in range(n//len(fam)//1024):
    z=mu+rng.standard_normal((1024,len(mu)))@L.T;ell=llh(mod,z)
    g=np.maximum(ell['a44'],ell['a49'])-np.maximum(ell['known'],ell['linear'])
    count+=int(np.sum(g>=gain));mx=max(mx,float(g.max()))
  p[label]=dict(n=n,at_least=count,p_plus_one=(count+1)/(n+1),maximum=mx)
 return p
def trial(y,err,sel,branch=None,scale=1.,remove=False,only=None,simulate=False):
 out=dict(n_e=int(sum(sel&(W==0))),n_f=int(sum(sel&(W==1))),indices=np.flatnonzero(sel).tolist())
 if not sel.any()or (remove and basis(sel,True).shape[0]<1):return out
 B,mod=modelset(sel,err,scale=scale,remove=remove,only=only)
 L=llh(mod,(B@y[sel])[None,:])
 scores={k:float(v[0])for k,v in L.items()}
 best=max(MAIN,key=lambda k:scores[k]);b=branch or best
 null=max(scores[k]for k in NULL)
 rival=max(scores[k]for k in MAIN+['a55'] if k!=b)
 out.update(logL=scores,selected=b,favored=best,gain=scores[b]-null,margin=scores[b]-rival,mirror=scores[b]-max(scores[k]for k in MIR))
 if simulate:out['simulation']=simulation(mod,out['gain'])
 return out
def score(rows,simulate=True):
 y,e,m=masks(rows);p=m['primary']
 check=trial(y,e,p,simulate=simulate)
 o=dict(n_received=len(rows),primary=check)
 if 'gain'not in check:
  o.update(status='insufficient coverage');return o
 b=check['selected']
 o['omission']=[dict(omit=int(i),**trial(y,e,p&(np.arange(len(S))!=i),b))for i in np.flatnonzero(p)]
 o['clean']=trial(y,e,m['clean'],b);o['wide']=trial(y,e,m['wide'],b)
 o['inflated']=trial(y,e,p,b,scale=1.5);o['curvature']=trial(y,e,p,b,remove=True)
 o['clock_e']=trial(y,e,p&(W==0),b);o['clock_f']=trial(y,e,p&(W==1),b)
 o['delete11']=trial(y,e,p,b,only='delete11')
 o['each_training']={key:trial(y,e,p,b,only=key)for key in M['known']}
 positive=lambda x:x.get('gain',-np.inf)>0
 full=check['n_e']>=4 and check['n_f']>=2 and o['clean']['n_e']>=3 and o['clean']['n_f']>=1
 criteria=dict(coverage=full,evidence=check['gain']>np.log(100),unique=check['margin']>np.log(10),signed=check['mirror']>np.log(10),null_trials=bool(simulate and max(z['p_plus_one']for z in check.get('simulation',{}).values())<.01),leave_each=all(positive(t)and t.get('margin',-np.inf)>0 and t.get('mirror',-np.inf)>0 for t in o['omission']),sensitivity=all(positive(o[k])for k in ('clean','wide','inflated','curvature','clock_e','clock_f','delete11')))
 o['criteria']={k:bool(v)for k,v in criteria.items()}
 o['nominal']=all(o['criteria'][k]for k in ('coverage','evidence','unique','signed','null_trials'))
 o['robust']=all(o['criteria'].values())
 o['status']='robust timing recovery only'if o['robust']else ('nominal only'if o['nominal']else('not recovered'if full else'insufficient coverage'))
 return o
