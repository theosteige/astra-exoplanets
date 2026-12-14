"""Select disjoint controls, checking prior masks and aliases, without observations."""
import sys
sys.path.insert(0,'.')
from repeat079_select import *
P=Path('findings/phot079')
q=table(P/'audit/guarded.csv.gz')
assert len(q)==66 and len(json.loads((P/'audit/inputs.json').read_bytes())['guards'])==141
for field in ('prior_pool','prior_fill','seen_calib','H18','other_late','prior_other_d'):
 q[field]=q[field].astype(float)
q['dmag']=abs(q.Kp.astype(float)-16.736)
q['matched']=q.dmag<=.5
q['known']=q.known=='True'
q['ranking']=q.ntic.eq('1')&(q.prior_tic=='False')&(q.idproof=='True')&q.epochcheck.astype(float).lt(2.)&q.prior.eq('')&q.exclusions.map(lambda x:set(x.split('|'))<=BENIGN)
q['positive']=q.epic.isin(['212069861','212088059'])
positive=q[q.positive]
assert len(positive)==2 and positive.known.all()
for row in positive.itertuples():
 assert set(row.exclusions.split('|'))==set('outerTESS TESSprior earlier past_more_hosts index_ps extra_inventory'.split())
q['all_guards']=q[['prior_pool','prior_fill','seen_calib','H18','other_late','prior_other_d']].min(axis=1)>405.
q['eligible']=q.all_guards&(q.positive|(~q.known&q.ranking))
q['matched']&=~q.positive
q['retained']=False
q['gap_predecessors']=np.nan
xyz=rows(table(D/'sample.csv').set_index('epic',drop=False).loc[q.epic])
chosen=[]
for i in q[q.eligible].sort_values(['positive','clear','dmag','epic'],ascending=[False,False,True,True]).index:
 gap=min((sep(xyz[i],xyz[j])for j in chosen),default=648000.)
 q.loc[i,'gap_predecessors']=gap
 if gap>405.:
  q.loc[i,'retained']=True;chosen.append(i)
k=q.iloc[chosen]
assert len(k)==18 and k.matched.sum()==7 and k.positive.sum()==2
t=table(D/'pdc_inputs.csv');t=t[t.code.eq('18')]
m=k.merge(t,on='epic',validate='one_to_one')
m['TESS']='forbidden';m['H16']='forbidden';m['c18']='previous_discovery'
m=m[['epic','tid','Gaia','ra','dec','pmra','pmdec','Kp','dmag','matched','clear','positive','train','test','TESS','H16','c18','gap_predecessors','H18','prior_pool','prior_fill','seen_calib','other_late','prior_other_d','channel']]
emit(P/'score.csv',q)
emit(P/'possible.csv',m)


"""Static C18 information upper bounds. No cadence or exposure products."""
from pathlib import Path
import io,sys,gzip,json,hashlib
import numpy as np,pandas as pd
from scipy.special import ndtr,ndtri
sys.path.insert(0,'.')
from block19_catalog import emit
P=Path('findings/phot079')
F=Path('design/interlock/audit/fields/gaia_211636079.tsv')
D=Path('design/repeat079')
def sha(b):return hashlib.sha256(b).hexdigest()
def census():
 b=gzip.decompress(Path(str(F)+'.gz').read_bytes())
 assert sha(b)==json.loads(Path(str(F)+'.json').read_bytes())['sha256']
 lines=[ln for ln in b.decode().splitlines()if ln and ln[0]!='#']
 a=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t',dtype={'Source':str})
 for k in ['RA_ICRS','DE_ICRS','pmRA','pmDE','Gmag','BP-RP','Plx']:a[k]=pd.to_numeric(a[k],errors='coerce')
 a.Source=a.Source.str.strip()
 T=a[a.Source=='657604302412651520'].iloc[0]
 assert np.abs(T.Gmag-16.607)<.01
 d=a.RA_ICRS-T.RA_ICRS
 x=3600*d*np.cos(np.deg2rad(T.DE_ICRS));y=3600*(a.DE_ICRS-T.DE_ICRS)
 for yr in (2015.,2016.,2018.5,2027.):
  a[str(yr)]=np.hypot(x+(a.pmRA.fillna(0)-T.pmRA)*.001*(yr-2016.),y+(a.pmDE.fillna(0)-T.pmDE)*.001*(yr-2016.))
 a['dG']=a.Gmag-T.Gmag;a['relative']=10**(-.4*a.dG)
 m=a.sort_values('2018.5')
 emit(P/'field.csv',m.iloc[:10])
 print(m[['Source','2018.5','Gmag','BP-RP','dG','relative']].iloc[:6].round(4).to_string(index=False))
 return m
CAD=29.4244/60./24.
M=16.736
RATE=2.1e5
def count(mag):return RATE*270*6.02*10**(-.4*(mag-12.))
def sensitivity(mag,rnoise,sky,sigma,projection):
 # Nominal 7x6 illustrative stamp. No C18 header has been requested.
 yy,xx=np.mgrid[:6,:7];x=xx.ravel()-3;y=yy.ravel()-2.5
 n=count(mag);base=270*rnoise**2+count(sky)
 hist=[]
 for i in np.arange(-4,5)*.125:
  for j in np.arange(-4,5)*.125:
   def prf(u,v):
    def response(t):return ndtr((t+.5)/sigma)-ndtr((t-.5)/sigma)
    return response(x-u)*response(y-v)
   f=prf(i,j)
   z=np.sqrt(np.maximum(f*n+base,1.))
   s=f/z
   if projection!='oracle':
    b=np.column_stack([np.ones_like(s),x,y,(prf(i+.001,j)-prf(i-.001,j))/.002,(prf(i,j+.001)-prf(i,j-.001))/.002])
    if projection=='row':
     b=np.column_stack([b]+[(y==k)*1. for k in np.unique(y)])
    b/=z[:,None]
    s=s-b@np.linalg.lstsq(b,s,rcond=1e-9)[0]
   hist.append((1.e6/(np.linalg.norm(s)*n),f.max(),1./(f@f)))
 return np.array(hist)
def draws(n=32000):
 c=D/'conditional.csv.gz'
 assert sha(c.read_bytes())==json.loads((D/'registration.json').read_bytes())['inputs'][str(c)]
 q=pd.read_csv(c)
 rng=np.random.default_rng(57107838)
 assert abs(q.weight.sum()-1.)<1e-5
 t=q.iloc[rng.choice(len(q),n,replace=True,p=q.weight/q.weight.sum())]
 pos=ndtr(t.post_mean.to_numpy()/t.post_sd.to_numpy())
 depth=t.post_mean.to_numpy()-t.post_sd.to_numpy()*ndtri(rng.random(n)*pos)
 assert np.min(depth)>=0.
 duration=t.duration.to_numpy()
 # Three nominal recurrence opportunities and 9 subexposure samples per bin.
 energy=[]
 for i in range(3):
  t0=(np.arange(-5.,6.)+rng.uniform(-.5,.5,n)[:,None])*CAD
  y=np.zeros_like(t0)
  for frac in (np.arange(.5,9.)/9.-.5):
   y+=np.clip((.5-np.abs(t0+frac*CAD)/duration[:,None])/.13,0.,1.)/9.
  energy.append(np.sum(y*y,axis=1))
 e=np.column_stack(energy)
 # This uniform good-event probability is an explicit hypothetical. No
 # actual campaign duty cycle or non-target timing pattern is consulted.
 visible=rng.random((n,3))<.8
 return depth,e,visible
def sim():
 depth,e,valid=draws()
 depths=[('raw',depth),('fixed',np.full_like(depth,2073.7634800747)),('weaker',np.full_like(depth,1555.3226100560))]
 out=[]
 for model,mag,noise,sky,size,floor in [('sharp',16.536,74,19.,.50,0.),('base',M,86,18.3,.65,0.),('base_noise',M,86,18.3,.65,450.),('faint',17.036,100,17.8,.8,600.),('broad',M,86,18.3,.85,0.)]:
  for variant in ['oracle','plane','row']:
   tab=sensitivity(mag,noise,sky,size,variant)
   low,sig,high=np.quantile(tab[:,0],[.16,.5,.84])
   eff=np.hypot(floor,sig)
   for kind,dep in depths:
    z=dep*np.sqrt(np.sum(e,axis=1))/eff
    zmiss=dep*np.sqrt(np.sum(e*valid,axis=1))/eff
    nvalid=np.sum(valid,axis=1)
    # Exact location detection upper limits ignoring timing aliases,
    # secondary, localization, transfer and residual-correlation gates.
    out.append(dict(model=model,mag=mag,rnoise=noise,sky=sky,width=size,floor=floor,method=variant,depth=kind,
        n=len(dep),nstar=count(mag),shot_ppm=1.e6/np.sqrt(count(mag)),sigma16=low,sigma84=high,sigma=sig,single=eff,
        peak=np.median(tab[:,1]),npix=np.median(tab[:,2]),med_depth=np.median(dep),
        z3=np.median(z),z2=np.median(dep*np.sqrt(e[:,:2].sum(1))/eff),
        power_3z46=np.mean(ndtr(z-4.6)),power_3z55=np.mean(ndtr(z-5.5)),
        proxy_p80_z46=np.mean(ndtr(zmiss-4.6)*(nvalid>=2)),proxy_p80_z55=np.mean(ndtr(zmiss-5.5)*(nvalid>=2))))
 a=pd.DataFrame(out);emit(P/'power.csv',a)
 print(a[(a.depth=='raw')&(a.method!='oracle')][['model','method','sigma','single','med_depth','z3','z2','power_3z55','proxy_p80_z55']].round(3).to_string(index=False))
if __name__=='__main__':census();sim()

if __name__=='__main__':
 p=P/'sha256.json'
 if p.is_file():
  for name,v in json.loads(p.read_bytes()).items():assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==v,name
  print('Verified',len(json.loads(p.read_bytes())),'files, no exposure access')
