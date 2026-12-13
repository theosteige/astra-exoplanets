"""Full-cadence sensitivity analysis. No TESS test visits are loaded."""
from deep_kernel import *
import native,triage,deep_inventory as plan
from scipy.ndimage import gaussian_filter1d
D2=Path('deeper')
def rawseq(tic,raw=False):
 q=load(tic,'tglc',0.,raw)
 original=searchbase=Path('observations')
 import search
 base=search.DEP
 try:
  search.DEP=D2/'native';u=search.load(tic,'archive',0.,raw)
 finally:search.DEP=base
 assert not set(q)&set(u)
 return dict(sorted({**q,**u}.items()))
def correct(tic,z):
 out={}
 for sec,v in z.items():
  for base in [D2/'native',DEP,Path('supplemental'),Path('tglc_data')]:
   f=base/str(tic)/f'{sec:03d}.json'
   if f.exists():break
  meta=json.loads(f.read_bytes());assert meta['tic']==tic and meta['sector']==sec
  out[sec]=native.scale_sap(v,meta.get('crowd'))
 return out

def trend(z,scale):
 t,y,cad,wn=z
 # Affine Gaussian smoothing in an irregular series with symmetric robust weights.
 step=max(cad,1./96.);q=(t-t[0])/step
 bins=np.rint(q).astype(int);n=bins[-1]+1;mesh=np.arange(n,dtype=float)
 width=max(4.,1.4*scale/step)
 keep=np.ones(len(t))
 def smooth(v):return gaussian_filter1d(np.bincount(bins,v,minlength=n),width,mode='constant',truncate=3.5)
 for j in range(3):
  w=smooth(keep);u=smooth(keep*q);xx=smooth(keep*q*q)
  yw=smooth(keep*y);xy=smooth(keep*q*y)
  det=w*xx-u*u
  fit=(yw*(xx-u*mesh)+xy*(w*mesh-u))/np.maximum(det,1.e-12)
  fit=np.where(det>1.e-10,fit,yw/np.maximum(w,1.e-8))
  resid=y-np.interp(q,mesh,fit)
  if j<2:keep=1./(1.+(resid/max(2.75*wn,3.*mad(resid)))**4)
 return t,np.ascontiguousarray(resid),cad,wn
def rank(tic,seq,x):
 h=info()[0][tic];lo=max(5.,h.p_in);hi=min(120.,h.p_out)
 if hi<=lo:return []
 processed={k:trend(v,h.tau*np.cbrt(np.sqrt(lo*hi)))for k,v in seq.items()}
 return dense(processed,lo,hi,h.tau,(3.05/(109.08*h.rad))**2*1.e6)
def test(tic,seq,rows,visits,h):
 candidates=[]
 for s in [1,-1]:
  which=[x for x in rows if x['sign']==s and x['n']>=3 and x['ns2']>=2 and x['n2']>=3 and x['z']>=5.35 and x['drop']>=3.6 and x['qsum']/x['n']>=.72 and x['chi']<4.6 and x['worst']>=-1.5]
  for r in which[:10]:
   row=SimpleNamespace(**r)
   q=triage.forecast(row,visits)
   if not q and r['z']<7.75:continue
   g=triage.assess(seq,row)
   if not g or g['zc']<4.6 or g['leave']<3.25:continue
   candidates.append((r,g,q))
 if not candidates:return []
 sap=correct(tic,rawseq(tic,True));out=[]
 for r,g,q in candidates:
  a=triage.assess(sap,SimpleNamespace(**r))
  if not a:continue
  x=dict(tic=tic,host=h.name,rad=h.rad,teff=h.teff,mass=h.mass,tmag=h.tmag,**r,**g)
  x.update(sap_z=a['zc'],sap_dl=a['dln_fixed'],sap_leave=a['leave'],sap_depth=a['depthgp'],sap_details=a['details'],rr=h.rad*109.08*np.sqrt(g['depthgp']*1.e-6),flux=flux_at(r['p'],h.rad,h.mass,h.teff),tests=q,ntest=len(q))
  out.append(x)
 return out
from types import SimpleNamespace
def main(start=0,stop=999):
 plan.verify();st=time.monotonic()
 stars=pd.read_csv(D2/'stars.csv');h=info()[0]
 prior=triage.plan();valid={(int(r['tic']),int(r['sector']))for r in plan.read('prior_access.csv') if not r['history']}
 out=D2/'survey';out.mkdir(exist_ok=True)
 for j,x in enumerate(stars.iloc[start:stop].itertuples(index=False),start):
  tic=x.tic
  f=out/f'{tic}.json'
  if f.exists():continue
  seq=rawseq(tic);periods=rank(tic,seq,x)
  opt=test(tic,seq,periods,[v for v in prior[tic] if (tic,v.sector) in valid],h[tic])
  f.write_text(json.dumps(dict(tic=tic,sectors=list(seq.keys()),utc=now(),peaks=periods,screen=opt)))
  pos=[y['zc']for y in opt if y['sign']>0];neg=[y['zc']for y in opt if y['sign']<0]
  if j%5==0 or max(pos,default=0.)>6.:print(j,tic,x.name,'ns',len(seq),'trials',len(periods),'GPtrials',len(opt),'GP',round(max(pos,default=0.),2),round(max(neg,default=0.),2),'s',round(time.monotonic()-st,1),flush=True)
 print('done',now(),round(time.monotonic()-st,1))
if __name__=='__main__':main(*map(int,sys.argv[1:]))
