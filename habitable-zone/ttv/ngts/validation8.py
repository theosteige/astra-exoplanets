"""Check compiled weights against an independent sparse projection on synthetic sectors."""
from sim8 import *
import score8
def run():
 rng=np.random.default_rng(917521)
 z=load(FORECAST/'posterior.json');models=score8.families()[0];other=score8.families()[1]
 assert np.array_equal(models,draws(z[0]))
 ipr=124;pm,ep,h=models[ipr];normal={};inj={};errs=[]
 for sec,t,dt in visits():
  y=rng.normal(size=len(t))*10000./np.sqrt(24.*dt)
  u=((t-ep+pm*.5)%pm)-pm*.5;v=transit_fn(u,h,dt)
  raw=1.-y*1.e-6;added=1.-(y+26500.*v)*1.e-6
  normal[sec]=score8.light(t,raw,dt)[0];inj[sec]=score8.light(t,added,dt)[0]
  ref=inj[sec];X,a=matrices(t,dt,models,ref[3]*np.sqrt(24*dt))
  C=score8.templates(ref,models,1,1)[:,0]
  assert np.array_equal(a,C[:,2])
  num=X@(ref[1]/ref[3]);info=np.array(X.multiply(X).sum(axis=1)).ravel()
  errnum=float(np.max(abs(num-C[:,0])));errinfo=float(np.max(abs(info-C[:,1])))
  assert errnum<1.e-11 and errinfo<1.e-16
  errs.append(dict(sec=sec,num=errnum,info=errinfo))
 print('Agreement',max(x['num']for x in errs),max(x['info']for x in errs),flush=True)
 out={}
 for name,data,templates,sg in [('null',normal,models,1),('injected',inj,models,1),('mirror',inj,other,-1)]:
  trial=score8.evaluate(data,templates,sg)
  out[name]={k:v for k,v in trial.items()if k!='raw_zero_shift_z'}
  print(name,round(trial['score'],3),trial['first_gate'],trial['null_p'],round(trial['ppm'],2),flush=True)
 assert out['injected']['first_gate']and not out['null']['first_gate']and not out['mirror']['first_gate']
 return dict(errors=errs,synthetic=out)
if __name__=='__main__':
 p=FORECAST/'quality.json';a=run()
 if p.exists():assert load(p)==a
 else:record(p,a)
