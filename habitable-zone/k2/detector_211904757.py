"""Assess detector-specific signals and fit independent motion predictors from nearby stars."""
from injections_211904757 import *
from joint import win
from compare_fetch_211904757 import members,PROV,DEST
from warnings import catch_warnings,simplefilter

@lru_cache()
def controls(c):
 prov={(int(s['epic']),int(s['campaign'])):s for s in csv.DictReader(PROV.open())}
 d,_,_,header,_=pixels(c);lo=int(d['CADENCENO'].min());n=int(d['CADENCENO'].max())+1-lo
 ids=[];matrix=[]
 for e,cc,chan,f,u in members():
  if cc!=c or (e,c)not in prov:continue
  q=prov[(e,c)]
  if int(q['channel'])!=header['CHANNEL']:continue
  p=A/f;assert sha(p.read_bytes())==q['sha256']
  with fits.open(p,memmap=False)as h:
   a=h[1].data
   i=a['CADENCENO'].astype(int)-lo
   use=(i>=0)&(i<n)&((a['SAP_QUALITY'].astype(int)&1130799)==0)
   if sum(use)<500:continue
   cube=np.full((5,n),np.nan)
   for k,col in enumerate(['PDCSAP_FLUX','SAP_FLUX','MOM_CENTR1','MOM_CENTR2','SAP_BKG']):
    cube[k,i[use]]=a[col][use]
   matrix.append(cube);ids.append(e)
 return lo,np.array(matrix),ids
def directly():
 params=np.median(drawtable(),axis=0);e,p,d,g,h=params
 rows=[];ev=[]
 for c in CYCLES:
  v,*_=pixels(c)
  lo,matrix,ids=controls(c)
  times=np.full(matrix.shape[-1],np.nan);times[v['CADENCENO'].astype(int)-lo]=v['TIME']
  # Use target times for all comparison observations at the same spacecraft cadence.
  for a,epic in zip(matrix,ids):
   for j,source in enumerate(['PDC','SAP']):
    ok=np.isfinite(times)&np.isfinite(a[j])&(a[j]>0)
    t=times[ok];y=(a[j,ok]/np.median(a[j,ok])-1.)*1.e6
    if len(t)<500:continue
    sig=max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])*.70710678)
    group=[]
    for cycle in CYCLES[c]:
     center=e+p*cycle;u=win(t,y,sig,center,d,degree=1,bound=4.)
     if not u:continue
     u.j=int(cycle);u.camp=c
     q=diagnostics(u,e,p,d,g)
     if q:group.append(q)
    if len(group)>=2:
     rows.append(dict(epic=epic,camp=c,source=source,**weighted(group)))
     ev+= [dict(epic=epic,source=source,**r)for r in group]
  for label in ['PDC','SAP']:
   x=[a for a in rows if a['camp']==c and a['source']==label]
   top=max(x,key=lambda a:a['z'])
   print('direct',c,label,len(x),'best',top['epic'],'z',round(top['z'],2),'drop',round(top['drop'],2),
         'n_3sigma',sum(a['z']>3. for a in x),flush=True)
 save(DEST/'detector_clock.csv',rows);save(DEST/'detector_per_event.csv',ev)
def features(a,mid,radius,safe):
 lo,F,ids=controls(a.c)
 k=abs(a.t-mid)<radius
 z=F[:,1:,a.nos[k]-lo].reshape(-1,sum(k))
 ok=np.isfinite(z[:,safe]).sum(1)>.72*sum(safe)
 z=z[ok];m=np.nanmedian(z[:,safe],axis=1)
 sigma=np.nanmedian(abs(z[:,safe]-m[:,None]),axis=1)*1.4826
 q=(sigma>0)&np.isfinite(sigma)
 x=(z[q]-m[q,None])/sigma[q,None]
 x=np.nan_to_num(np.clip(x,-5.5,5.5))
 # Orthonormal detector components from independent stars, excluding the event
 # when learning the projection for the target positions.
 _,s,basis=np.linalg.svd(x[:,safe].T,full_matrices=False)
 return x.T@basis[:12].T/(s[:12]/np.sqrt(sum(safe)))[None,:]
def block(a,ephem,j,radius=5.5):
 c=ephem[0]+j*ephem[1];k=abs(a.t-c)<radius
 x=a.t[k];F=a.F[k];E=a.err[k]
 safe=(abs(x-c)>.17)&(abs(phase(x,ephem[1],ephem[0]))>.17);M=features(a,c,radius,safe)
 X=a.x[k];u,v=((X-np.median(X[safe],axis=0))/np.maximum(np.std(X[safe],axis=0),.01)).T
 R=np.column_stack((u,v,u*u,v*v,u*v,u**3,v**3,u**4,v**4))
 y=np.polynomial.legendre.legvander((x-c)/radius,3)
 for label,extra in [('independent5',M[:,:5]),('independent12',M[:,:12]),
                     ('position_plus5',np.column_stack((R,M[:,:5]))),('position_plus12',np.column_stack((R,M[:,:12])))]:
  H=np.column_stack((y,extra));kernel=(1.-((x-c)/radius)**2)**2
  w=kernel*safe;alpha=w.copy()
  for i in range(6):
   sw=H.T*alpha;C=sw@H
   Q=np.linalg.solve(C+np.eye(len(C))*1.e-6,sw)
   model=H@(Q@F);D=F-model
   b=D[:,a.ap['2.35']].sum(1);sd=max(mad(b[safe]),1.e-6)
   sigma=np.maximum(np.median(abs(D[safe]-np.median(D[safe],axis=0)),axis=0)*1.4826,1.e-6)
   pix=np.sqrt(np.mean(np.minimum((D/sigma)**2,70.),1))
   wt=1./(1.+(b/(3.7*sd))**4)/(1.+(pix/2.9)**4)
   alpha=w*wt
  hat=np.sum(H*Q.T,axis=1);pr=D/np.maximum(.5,1.-hat)[:,None]
  cov=pr.T@((alpha/alpha.sum())[:,None]*pr)+np.diag(.075*np.median(E[safe]**2,axis=0))+np.eye(F.shape[1])*1.e-7
  vv=SimpleNamespace(t=x,flux=F,model=model,res=D,pool=safe&(wt>.46)&(kernel>.02),press=pr,cov=cov,sig=sd,
      pos=X,cadence=a.nos[k],apres=b)
  z=window(a,vv,c,ephem);z.j=int(j);calibrate(z)
  yield label,z
def auxiliary():
 ep=np.median(drawtable(),axis=0);bykey={};summary=[];detail=[]
 for c in CYCLES:
  a=frame(c)
  for j in CYCLES[c]:
   for label,z in block(a,ep,j):
    bykey.setdefault(label,[]).append(z)
    detail.append(dict(model=label,camp=c,cycle=j,**lin([z])))
 dist={int(r['cycle']):int(r['nearest_reset_cadences'])for r in csv.DictReader((BASE/'pointing_sensitivity.csv').open())}
 for label,blocks in bykey.items():
  for c in [0,5,16,18]:
   for guard in [-1,1,2]:
    data=[z for z in blocks if (not c or z.cam.c==c)and dist[z.j]>guard]
    if len(data)<2:continue
    fit=lin(data)
    hits=[dict(depth=lin([z])['estimate'],err=lin([z])['estimate']/lin([z])['z'])for z in data]
    scores=weighted(hits)
    summary.append(dict(model=label,camp=c,guard=guard,n=len(data),**fit,err=scores['err'],drop=scores['drop'],chi=scores['chi']))
    if not c:
     print(label,guard,'z,depth,E,N,Δχ²',np.round([fit[k]for k in ['z','estimate','east_fit','north_fit','delta_chisq']],3),'loo',round(scores['drop'],2),flush=True)
 save(DEST/'external_motion.csv',summary);save(DEST/'external_motion_events.csv',detail)
if __name__=='__main__':directly();auxiliary()
