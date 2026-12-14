"""Small-mass numerical response of known transit clocks to a trial planet.

All fits are discovery-only. This linearized, circular response is a screen, not
the nonlinear interacting posterior needed to identify a real planet.
"""
from periodogram import *
sys.path.append(str(Path(os.environ['OLD'])/'.deps'))
import ttvfast
from scipy.linalg import block_diag
from scipy.spatial.distance import cdist
M0=1/332946.0487
def clocks(d,m,mode='base',control=None):
 zz=[]
 for koi,g in d.groupby('KOI'):
  if control is not None and koi!=control:continue
  w=m[m.KOI==koi].iloc[0]
  if control is None and (w.P_in/w.koi_period>3.50 or w.koi_period>w.P_out*3):continue
  if mode!='all':g=g[g.Over==0]
  if mode=='clean':g=g[(g.Out==0)&g['f_O-C'].isna()]
  if len(g)<7:continue
  o=obs(g);A=o.x;labels=[]
  if control is None and mode!='linear':
   for pair in pairs(w,m):
    if pair['order']==3 or abs(pair['detune'])>(.047 if pair['order']==1 else .018):continue
    if o.n-A.shape[1]<6:continue
    for harm in (1,2):
     if harm==2 and o.n<25:continue
     f=pair['f']*harm
     if f*o.span<.1 or f>0.5/o.p:continue
     z=2*np.pi*f*(o.t-550)
     A=np.column_stack((A,np.cos(z),np.sin(z)));labels.append([harm,round(f,9)])
  q=np.linalg.qr(A/o.e[:,None],mode='reduced')[0]
  r=o.y/o.e-q@(q.T@(o.y/o.e))
  noise=max(1,mad(np.diff(r))/np.sqrt(2))*np.sqrt(o.n/(o.n-A.shape[1]))
  # Only use the robust scale for screening. It can absorb true signals.
  o.sigma=o.e*noise*np.maximum(1,np.abs(r)/(4.5*noise))
  q=np.linalg.qr(A/o.sigma[:,None],mode='reduced')[0]
  o.proj=(np.eye(o.n)-q@q.T)/o.sigma
  o.labels=labels
  o.npar=A.shape[1]
  zz.append(o)
 return sorted(zz,key=lambda o:o.p)
def template(zz,ms,px,phase,steps=21,mass=1.,ecc=0.,omega=0.):
 # Epoch at 550 days anchors orbital phase measured in cycles. Epoch elements
 # here are osculating at t=40, with the hypothetical body at edge-on geometry.
 tstart=40.
 args=[(o.p,1e-11,90.+360.*(tstart-o.t0)/o.p,0.,0.)for o in zz]
 args.append((px,mass*M0,90.+360.*((tstart-550.)/px-phase)-omega,ecc,omega))
 args=sorted(args)
 bodies=[ttvfast.models.Planet(float(mu),float(p),float(e),90.,0.,float(w),float(a%360))for p,mu,a,e,w in args]
 pos=ttvfast.ttvfast(bodies,float(ms),tstart,float(min(v[0]for v in args)/steps),1105.)['positions']
 try:n=pos[2].index(-2.)
 except ValueError:n=next((i for i,tm in enumerate(pos[2])if tm<=0.),len(pos[2]))
 planet=np.asarray(pos[0][:n]);times=np.asarray(pos[2][:n]);out=[]
 if n==0:return
 for j,o in enumerate(zz):
  gridtimes=o.t0+o.p*o.k
  pred=times[planet==(j+(px<o.p))]
  if not len(pred):return
  r=np.searchsorted(pred,gridtimes);ri=r.clip(0,len(pred)-1);le=(r-1).clip(0,len(pred)-1)
  best=pred[np.where(abs(pred[ri]-gridtimes)<abs(pred[le]-gridtimes),ri,le)]-gridtimes
  if np.max(abs(best))>.13*o.p:return
  out.append(best*1440)
 return np.concatenate(out)
def scope(zz,m):
 if not zz:return
 ix=np.concatenate([o.k*0+o.ko for o in zz]);ms=m.M.iloc[0]
 return ns(zz=zz,m=m,ms=ms,ids=ix,W=block_diag(*[o.proj for o in zz]),y=np.concatenate([o.y for o in zz]),s=np.concatenate([o.sigma for o in zz]))
def gridtest(sysx,low,high,oversample=8,nphase=12):
 n=int(np.ceil((1/low-1/high)*1050*oversample))
 freqs=np.linspace(1/high,1/low,n+1)
 grid=[];raw=[]
 for px in 1/freqs:
  if any(abs(px/o.p-1)<.075 for o in sysx.zz):continue
  for j in range(nphase):
   phase=j/nphase
   z=template(sysx.zz,sysx.ms,px,phase)
   if z is None:continue
   grid.append((px,phase));raw.append(z)
 if not grid:return
 raw=np.stack(raw)
 R=raw@sysx.W.T
 strength=np.linalg.norm(R,axis=1)
 return ns(grid=np.array(grid),R=R/np.maximum(1.e-12,strength)[:,None],strength=strength,raw=raw)
def assess(sysx,h,nboot=1023):
 rng=np.random.default_rng(883115+int(sysx.m.KIC.iloc[0]))
 y=sysx.W@sysx.y
 score=h.R@y
 maxsn=np.minimum(np.maximum(score,0),10*h.strength)
 gain=maxsn*(2*score-maxsn)
 neg=np.minimum(np.maximum(-score,0),10*h.strength)
 gneg=neg*(-2*score-neg)
 k=int(np.argmax(gain));k1=int(np.argmax(score));k2=int(np.argmax(gneg))
 sig=h.R[k];amp=maxsn[k];norm=h.strength[k]
 # Wild residual null with identical period-phase trials, nuisance regressors and mass bound.
 lt=0;lt0=0
 for j in range(0,nboot,64):
  b=rng.choice([-1.,1.],size=(len(y),min(nboot-j,64)))*y[:,None]
  s=h.R@b
  v=10*h.strength[:,None]
  val=np.clip(s,0,v)
  lt+=(np.max(val*(2*s-val),axis=0)>=gain[k]-1e-9).sum()
  lt0+=(np.max(s,axis=0)>=score[k1]-1e-9).sum()
 separate=[]
 for o in sysx.zz:
  ok=sysx.ids==o.ko
  separate.append((o.ko,o.n,round(float((sig[ok]*y[ok]).sum()),3),round(float(np.linalg.norm(sig[ok])),4),o.labels))
 return dict(n=len(y),nclock=len(sysx.zz),ntrial=len(gain),Px=h.grid[k,0],phase=h.grid[k,1],Mfit=score[k]/norm,z=score[k],gain=gain[k],negative=gneg[k2],pnegative=h.grid[k2,0],wild=(lt+1)/(nboot+1),max_3=3*h.strength.max(),max_10=10*h.strength.max(),unbounded_z=score[k1],unbounded_M=score[k1]/h.strength[k1],unbounded_P=h.grid[k1,0],unbounded_wild=(lt0+1)/(nboot+1),clocks=json.dumps(separate))
def data():
 d,m,a=input_tables()
 assert digest('flags.csv')=='0b8b1b19b68441e1c9b40f9f19b802cc0eede3797cbd29b07cff7e8413d015c3'
 d=d.merge(pd.read_csv('flags.csv'),on=['KOI','N','tn'],validate='1:1')
 assert len(d)==6060
 return d,m,a
# Known interacting controls. Analyze the named transiting clock with no
# information from the other planet's observed transit residuals.
BENCH={137.01:(14.859,1.65,2.35),142.01:(22.2649,1.65,2.35),250.01:(17.251,1.22,1.75),377.01:(38.95,1.65,2.35),872.01:(57.011,1.36,2.1),448.02:(87.2,1.55,2.4)}
def run(mode='base',which=None):
 d,m,a=data(); st=time.monotonic();out=[]
 for num,idx in [(int(k),k)for k in BENCH]+[(int(j),None)for j in sorted(m[m.role=='science'].num.unique())]:
  if which and num not in which:continue
  v=m[m.num==num]
  s=scope(clocks(d[d.KOI.isin(v.KOI)],v,mode=mode,control=idx),v)
  if not s:
   print('skip',num);continue
  if idx is not None:
   truth,r1,r2=BENCH[idx];low=s.zz[0].p*r1;high=s.zz[0].p*r2
  else:
   truth=np.nan;low=v.P_in.iloc[0];high=v.P_out.iloc[0]
  h=gridtest(s,low,high)
  if h is None:continue
  ans=assess(s,h)
  out.append(dict(num=num,role=v.role.iloc[0],KIC=int(v.KIC.iloc[0]),truth=truth,low=low,high=high,**ans))
  print(round(time.monotonic()-st,1),num,len(s.zz),ans['n'],ans['ntrial'],*(round(ans[k],4) for k in ['Px','Mfit','gain','negative','wild','max_10','unbounded_P','unbounded_z']),flush=True)
  filename='dynamics_'+mode+(''if not which else '_subset')+'.csv'
  pd.DataFrame(out).to_csv(filename,index=False,float_format='%.10g')
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'base',list(map(int,sys.argv[2:])))
