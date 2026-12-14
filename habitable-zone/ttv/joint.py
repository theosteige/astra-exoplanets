"""Bilateral anti-phase versus common-phase timing screen on disjoint transit clocks."""
from dynamical import *
import itertools
def prep(row,m,d,mode,mask):
 g=d[(d.KOI==row.KOI)&(d.Over==0)]
 if mode=='clean':g=g[(g.Out==0)&g['f_O-C'].isna()]
 if len(g)<9:return
 o=obs(g)
 f=[]
 if mask:
  for v in pairs(row,m):
   if v['order']>2 or abs(v['detune'])>(.047 if v['order']==1 else .018):continue
   for mult in ([1,2]if o.n>=25 else [1]):
    fr=v['f']*mult
    if .14/o.span<fr<.5/o.p and o.n-(2+len(f)*2)>=8 and all(abs(fr-z)*o.span>.1 for z in f):f.append(fr)
 X=o.x
 for fr in f:
  ang=2*np.pi*fr*(o.t-550);X=np.column_stack([X,np.cos(ang),np.sin(ang)])
 q=np.linalg.qr(X/o.e[:,None],mode='reduced')[0]
 r=o.y/o.e-q@(q.T@(o.y/o.e))
 # Use robust scale in all clocks, including known high-amplitude controls.
 o.error=o.e*max(1.,mad(np.diff(r))/np.sqrt(2))*np.sqrt(o.n/(o.n-X.shape[1]))
 o.error*=np.maximum(1.,abs(r)/(4.5*max(1.,mad(r))))
 Q=np.linalg.qr(X/o.error[:,None],mode='reduced')[0]
 o.W=np.eye(o.n)-Q@Q.T
 o.z=o.W@(o.y/o.error);o.nuisance=f
 return o
def basis_phase(o,f):
 theta=2*np.pi*f[:,None]*(o.t-550)
 B=(np.stack([np.cos(theta),np.sin(theta)],axis=1)/o.error)@o.W
 # Symmetric whitening retains the phase orientation of sine and cosine.
 D,U=np.linalg.eigh(B@B.transpose(0,2,1));ok=D[:,0]>1e-5*D[:,1]
 D=np.maximum(D,1e-15)
 A=(U*(D**-.5)[:,None,:])@U.transpose(0,2,1)@B
 A[~ok]=0.
 return A
def coherent(x,y):
 dx=np.linalg.norm(x,axis=1);dy=np.linalg.norm(y,axis=1)
 agree=np.sum(x*y,axis=1)/np.maximum(dx*dy,1e-12)
 return np.minimum(dx,dy)*agree
def one(a,b,roll=False,nboot=511):
 f=np.arange(.55/min(a.span,b.span),min(.493/a.p,.493/b.p,1/27.),1/(12*max(a.span,b.span)))
 if not len(f):return
 A=basis_phase(a,f);B=basis_phase(b,f)
 x=A@a.z;y=B@b.z
 z=coherent(x,y);k=np.argmin(z);j=np.argmax(z)
 rng=np.random.default_rng(int(a.ko*100+1)*91+int(b.ko*100+.5))
 anti=common=0
 for start in range(0,nboot,64):
  n=min(nboot-start,64)
  # Preserve cadence and sign-symmetric measurement scatter under the no-variation model.
  u=a.z[:,None]*rng.choice([-1.,1.],size=(a.n,n))
  v=b.z[:,None]*rng.choice([-1.,1.],size=(b.n,n))
  vals=coherent((A.reshape(-1,a.n)@u).reshape(len(f),2,n),(B.reshape(-1,b.n)@v).reshape(len(f),2,n))
  anti+=sum(vals.min(axis=0)<=z[k]+1e-8)
  common+=sum(vals.max(axis=0)>=z[j]-1e-8)
 return dict(k1=a.ko,k2=b.ko,n1=a.n,n2=b.n,span=min(a.span,b.span),anti=-z[k],Panti=1/f[k],ncycle=f[k]*min(a.span,b.span),wild=(anti+1)/(nboot+1),z1=np.linalg.norm(x[k]),z2=np.linalg.norm(y[k]),common=z[j],Pcommon=1/f[j],wild_common=(common+1)/(nboot+1),nuisance=json.dumps([a.nuisance,b.nuisance]))
def run():
 d,m,_=data();out=[]
 for mode,mask in [('base',False),('base',True),('clean',True)]:
  for K,w in m.groupby('KIC'):
   gg=d[d.KOI.isin(w.KOI)];c=[]
   for row in w.itertuples():
    a=prep(row,w,gg,mode,mask)
    if a is not None:c.append(a)
   for a,b in itertools.combinations(c,2):
    choice=one(a,b)
    if choice:out.append(dict(mode=mode,mask=mask,num=int(w.num.iloc[0]),role=w.role.iloc[0],KIC=K,**choice))
 o=pd.DataFrame(out)
 o.to_csv('joint.csv',index=False,float_format='%.12g')
 for (mode,mask,role),q in o.groupby(['mode','mask','role']):
  print(mode,mask,role,len(q),q.KIC.nunique(),'sig',sum(q.wild<.01),sum(q.wild_common<.01))
  print(q.nlargest(4,'anti')[['k1','k2','Panti','anti','wild','z1','z2','common','wild_common']].round(3).to_string(index=False))
if __name__=='__main__':run()
