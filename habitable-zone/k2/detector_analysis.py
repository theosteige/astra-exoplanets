"""Exact spacecraft cadence comparison for the C6 and C17 target images."""
from ephemeris_k2 import *
from ensemble import contrast
from detector_get import choices
from scipy.stats import percentileofscore
from warnings import catch_warnings,simplefilter
def groups(c,provenance,det_chan,mincad):
 rows=[]
 for e,cc,f,u in choices():
  if c!=cc or (e,c)not in provenance:continue
  z=provenance[e,c]
  if int(z['channel'])!=det_chan:continue
  path=A/f;assert sha(path.read_bytes())==z['sha256']
  with fits.open(path,memmap=False)as h:
   assert h[0].header['CHANNEL']==det_chan and h[0].header['CAMPAIGN']==c and h[0].header['KEPLERID']==e
   v=h[1].data
   x=v['CADENCENO'].astype(int)-mincad
   q=v['SAP_QUALITY'].astype(int);good=(q&1130799)==0
   z=[]
   for col in ['PDCSAP_FLUX','SAP_FLUX']:
    y=v[col].astype(float)
    use=np.isfinite(y)&good&(y>0)
    if not use.any():break
    s=contrast((y[use]/np.median(y[use])-1.)*1.e6,x[use])
    if s is None:break
    z.append(s)
   if len(z)==2:rows.append(z)
 return np.array(rows)
def report():
 p=BASE/'detector_provenance.csv'
 provenance={(int(r['epic']),int(r['campaign'])):r for r in csv.DictReader(p.open())}
 e,p,d,g,h=np.median(drawtable(),axis=0);stats_all=[];events=[];long=[]
 for c,js in CYCLES.items():
  v,hdu,ap,head,meta=pixels(c)
  cad=v['CADENCENO'].astype(int);m0=int(cad.min())-20
  X=groups(c,provenance,head['CHANNEL'],m0)
  assert len(X)>40
  t=v['TIME'].astype(float);dt=phase(t,p,e)
  support=shape(dt,d,g)
  w=((v['QUALITY'].astype(int)&1130799)==0)&np.isfinite(t)
  inevent=w&(support>.08)
  dv=np.hypot(np.r_[0.,np.diff(v['POS_CORR1'])],np.r_[0.,np.diff(v['POS_CORR2'])])
  print('channel',c,head['CHANNEL'],'controls',len(X),'event exposures',inevent.sum(),flush=True)
  for n,key in enumerate(['PDC','SAP']):
   z=X[:,n,cad-m0];N=np.isfinite(z).sum(axis=0)
   with catch_warnings():
    simplefilter('ignore',RuntimeWarning)
    M=np.nanmedian(z,axis=0)
    S=np.nanmedian(abs(z-M),axis=0)*1.4826
    f=np.divide((z>3.).sum(0),N,out=M*0.,where=N>0)
    rp=np.divide((z<-3.).sum(0),N,out=M*0.,where=N>0)
   good=(N>=.45*len(X))&w&np.isfinite(M)
   i=inevent&good
   ok=good&~inevent
   def pct(v,ref):return percentileofscore(ref[np.isfinite(ref)],v)
   terms=np.nan_to_num(z[:,i]);a=np.isfinite(z[:,i])*support[i];norm=(a*a).sum(1)
   score=(a*terms).sum(1)/np.sqrt(np.maximum(.001,norm))
   q=dict(campaign=c,channel=head['CHANNEL'],which=key,controls=len(X),available=int(i.sum()),
    expected=int(inevent.sum()),median_M=float(np.median(M[i])),max_M=float(np.max(M[i])),max_f=float(np.max(f[i])),
    max_rise=float(np.max(rp[i])),max_scatter=float(np.max(S[i])),largest_control=float(np.max(score)),
    median_control=float(np.median(score)),mad_control=float(mad(score)))
   print(key,'count',q['available'],'maxmedian',round(q['max_M'],3),'frac3',round(q['max_f'],3),'maxsame',round(q['largest_control'],3),flush=True)
   stats_all.append(q)
   for k in np.flatnonzero(w&(abs(dt)<.18)):
    a=dict(campaign=c,which=key,cycle=round((t[k]-e)/p),cadence=cad[k],t=t[k],phase_hr=dt[k]*24.,
      template=support[k],quality=v['QUALITY'][k],n=N[k],median=M[k],median_pct=pct(M[k],M[ok]),
      robust_scatter=S[k],dip_rate=f[k],rise_rate=rp[k],roll_delta=dv[k],roll_pct=pct(dv[k],dv[ok]))
    long.append(a)
    if inevent[k]:events.append(a)
  for j in js:
   center=e+p*j
   mask=(abs(t-center)<.19)
   for i in np.flatnonzero(mask):
    val=v[i];row={name:val[name] for name in ['QUALITY','CADENCENO','POS_CORR1','POS_CORR2']}
    row.update(camp=c,cycle=int(j),bkjd=t[i],delta_hr=dt[i]*24.,shape=support[i],bkg=np.nanmedian(val['FLUX_BKG']),
       cosmic=int((np.nan_to_num(val['COSMIC_RAYS'])!=0).sum()))
    report.rows.append(row)
 save(BASE/'detector_summary.csv',stats_all);save(BASE/'detector_events.csv',events);save(BASE/'detector_wings.csv',long)
 save(BASE/'spacecraft_status.csv',report.rows)
report.rows=[]
if __name__=='__main__':report()
