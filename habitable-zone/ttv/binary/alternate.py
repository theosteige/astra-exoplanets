"""Static risk analysis, keep the original TIC-missing and color-magnitude exclusions visible."""
from sensitivity import *
import re
def run():
 s=read(D/'static/nea_stellar.csv'); ident=keyed('identity.csv'); mains=keyed('initial.csv');idx=keyed('menu.csv'); other=[];mt=keyed('triage.csv')
 koi=read(D/'all_kois.csv');prf=read(D/'known_prf.csv')
 for v in s:
  source=re.sub('<[^>]*>','',v['st_refname']).replace('&amp;','&').replace('&nbsp;',' ').strip()
  k=next(r['KIC']for r in mains.values()if r['kepler_name'].split()[0]==v['hostname'])
  params=[num(v[x])for x in ['st_teff','st_rad','st_mass']]
  l=10.**num(v['st_lum'])if v['st_lum']else 0.
  band=zone(*params,L=l)
  if not band:continue
  if any(q['source']==source and q['KIC']==k and all(abs(z-q[t])<.00001 for z,t in zip(params,['Teff','R','M']))for q in other):continue
  other.append(dict(KIC=k,name=v['hostname'],source=source,Teff=params[0],R=params[1],M=params[2],L=band[5],met=v['st_met'],P1=band[0],P2=band[1]))
 write(D/'stellar_checks.csv',other)
 scores=[]
 for k in ('7870390','3426367','10990886'):
  q=cast(mains[k]);mf=mt[k];nominal=idx[k];info=keyed('cross.csv')[k]
  peer=[a for a in other if a['KIC']==k]
  assert peer
  if k=='7870390':
   fit=next(v for v in peer if 'Mann' in v['source']and'2013' in v['source'])
   h1=fit['P1'];h2=fit['P2'];typ='Mann 2013'
  else:
   # Equal-light pair as a purely stress case. Adopt one half of system luminosity
   # and approximate the individual secondary mass at 80 percent of the single-star estimate.
   h1,h2,*_=zone(q.Teff if isinstance(q.Teff,float)else float(q.Teff),q.Rad/math.sqrt(2),q.Mass*.8,float(q.lum)*.5)
   h1=max(h1,num(mf['Pmin']));h2=min(h2,num(mf['Pmax']));typ='equal-light scenario'
  geo=dict(sep=num(mf['neighbor'])-.3,h1=h1,h2=h2,dilution=float(mf['scale_R'])**2)
  v=model(q,nominal,[r for r in koi if r['kepid']==k],[r for r in prf if r['kepid']==k],geo,N=16384)
  scores.append(dict(v,model=typ,cmd=info['FlagCMD'],DMGmag0=info['DMGmag0'],conditional_status='missing TIC only'if k=='7870390'else 'unresolved identity'))
  print(k,typ,*[round(v[t],5)for t in ['h1','h2','common3','common2','room16','room23','common','rocky','conservative','zmin','zstress']])
 write(D/'alternate.csv',scores)
if __name__=='__main__':run()
