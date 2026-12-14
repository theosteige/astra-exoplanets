"""Prespecified competing clocks with no period or phase fitting."""
from verify_score import phasebank,quarter,summarize
from filtering import residual
import numpy as np
def rivals(k,pred,curves):
 p,e,d=pred['nominal']
 prepared=[quarter(*x)for x in curves];prepared=[x for x in prepared if x is not None]
 def evaluate(x,c):
  b=phasebank(dict(nominal=x),c,integrated=False)
  return dict(nominal=x,psf=summarize(b),sap=summarize(b,1))
 out={}
 for label,off in [('lead',-1),('trail',1)]:
  out[label]=evaluate([p,e+d*off,d],prepared)
 if k==5357887:
  # The 10.361 d clock is a non-HZ rival. Drop every cadence near the
  # 41.444 d windows before looking at the disjoint additional transits.
  filtered=[]
  for m,t,s,v in curves:
   ok=abs(residual(t,p,e))>3.5*d
   z=quarter(m,t[ok],s[ok],v[ok])
   if z is not None:filtered.append(z)
  out['fourth']=evaluate([p/4.,e,d/4.**(1./3.)],filtered)
 return out
def decision(pos,neg,r):
 if pos['status']!='recovered for follow-up':return pos['status']
 if neg['status']=='recovered for follow-up':return 'brightening veto'
 for label in ['lead','trail']:
  x=r[label]['psf']
  if x['covered']and x['z']<=-max(4.,pos['primary']['z']):return 'brightening shoulder veto'
 if 'fourth'in r:
  x=r['fourth']['psf']
  if not x['covered']:return 'alias coverage insufficient'
  if x['z']>=3.:return 'shorter alias unresolved'
 return 'recovered for follow-up'
