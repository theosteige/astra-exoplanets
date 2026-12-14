"""Training-only transit vs local detector discontinuity comparison, distinct from the Marshall classifier."""
from clock import input_rows
from evidence import *
from design import save
from reference import isolate
def windows(x,d):
 # Exposure-integrated ingress steps and egress steps in the sign of interest.
 u=x[:,None]+(LC/d)*((np.arange(13)+.5)/13.-.5)
 yield 'transit',shape(x*d,d)
 for sign in [1,-1]:
  edge='before'if sign==1 else 'after'
  for t in (-.80,-.65,-.50,-.35,-.20,0.):
   s=sign*u-t
   for tau in (None,.2,.5,1.,2.,4.):
    loss=s>=0
    if tau is not None:loss=loss*np.exp(-np.maximum(0.,s)/tau)
    yield f'{edge}_{t}_{tau}',loss.mean(axis=1)
def trial(z,t,p,s,noise,v,u):
 d=u['d'];x=(t-v['t'])/d;choose=abs(x)<3.5;x=x[choose]
 raw=np.stack((p[choose],s[choose]),axis=1)*u['sign']
 sigma=np.asarray([noise,max(3.,mad(np.diff(s)[np.diff(t)<1.08*LC])/2.**.5)])
 off=abs(x)>.78
 if min(sum(x<-.78),sum(x>.78))<3 or sum(off)<9:return None
 X=np.column_stack((np.ones_like(x),x,x*x))
 res=raw-X@np.linalg.lstsq(X[off],raw[off],rcond=None)[0]
 scatter=np.maximum(.85*sigma,[mad(y)for y in res[off].T])
 # Do not clip any potential step edge. Apply a shared symmetric rule away from the event.
 keep=np.all(abs(res)<5.5*scatter,axis=1)|~off
 m=windows(x[keep],d);labels,bank=zip(*m)
 H=np.array(bank).T
 Q=np.linalg.qr(X[keep],mode='reduced')[0]
 Y=raw[keep];Y-=Q@(Q.T@Y)
 H-=Q@(Q.T@H)
 iv=1./scatter**2;N=(H.T@Y)*iv;I=(H*H).sum(axis=0)[:,None]*iv
 if np.any(I[0]<=0):return None
 out=dict(q=v['q'],n=v['n'],samples=len(x),clip=int(sum(~keep)),time=v['t'])
 fit(np.maximum(0.,N),I,labels,out)
 return out,N,I,labels
def fit(N,I,labels,w):
 for col,k in enumerate(['PDC','SAP']):
  q=np.maximum(N[:,col],0.)**2/np.maximum(I[:,col],1.e-18)
  top=1+int(np.argmax(q[1:]));w[k]=dict(transit_gain=float(q[0]),step_gain=float(q[top]),step=labels[top],step_advantage=float(q[top]-q[0]))
def assess(data,u):
 ev=observations(data,u);tables=[];used=[]
 for v in ev:
  z=next(vv for vv in data if vv[0]['q']==v['q'])
  a=trial(*z[:5],v,u)
  if a is None:continue
  tables.append(a);used.append(v)
 assert tables
 outputs,N,I,labels=zip(*tables)
 stacked={};fit(np.sum(N,axis=0),np.sum(I,axis=0),labels[0],stacked)
 stress=[]
 for threshold in (0.,4.,10.):
  removed=[a['n']for a in outputs if max(a['PDC']['step_advantage'],a['SAP']['step_advantage'])>threshold]
  ans=measure([e for e in used if e['n']not in removed])
  stress.append(dict(threshold=threshold,excluded=removed,metrics=ans))
 return dict(events=outputs,stacked=stacked,omit=stress)
def run(root):
 summary=[];record={}
 cases=[(name,k,u,prepare(k,root/'derived',unmask=skip))for name,k,u,skip in input_rows(root)]
 # Published 608-day candidate as a systematics challenge on its original discovery data.
 for m in rows(BASE/'masks.csv'):
  if m['kepid']!='6443274':continue
  u=dict(P=float(m['period']),E=float(m['epoch']),d=float(m['hours'])/24.,sign=1)
  cases.append(('6443274_'+m['label'],6443274,u,isolate(6443274,root/'derived',u['P'])))
 for key,k,u,data in cases:
  z=assess(data,u);record[key]=z
  worst=lambda col:max(o[col]['step_advantage']for o in z['events'])
  st=z['omit'][1];loo=st['metrics'].get('nominal');loose=z['omit'][2]
  q=dict(key=key,KIC=k,sign=u['sign'],n=len(z['events']),worst_PDC=worst('PDC'),worst_SAP=worst('SAP'),omit_gt4=len(st['excluded']),z_after_4=loo,omit_gt10=len(loose['excluded']),z_after_10=loose['metrics'].get('nominal'),coherent_diff=z['stacked']['PDC']['step_advantage'],coherent_sap=z['stacked']['SAP']['step_advantage'])
  summary.append(q)
  print(key,len(z['events']),*[round(q[k],2)if q[k]is not None else None for k in ['worst_PDC','worst_SAP','omit_gt4','z_after_4','omit_gt10','coherent_diff','coherent_sap']],flush=True)
 save(root/'discontinuities.csv',summary)
 (root/'discontinuities.json.gz').write_bytes(gzip.compress(json.dumps(record,allow_nan=False,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':run(BASE)
