"""Static lead census, including short and early quarter assignments."""
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
D=Path(__file__).resolve().parent
spec=spec_from_file_location('elongated_metadata',D/'longbaseline.py');m=module_from_spec(spec)
import sys
sys.path=sys.path[1:] # Defer to the parent timing project for stellar catalog helpers.
spec.loader.exec_module(m)
from census import readcat,xyz
import numpy as np,pandas as pd
def collect():
 g=m.records()
 ks=readcat('ks.csv.gz');go=ks[ks.kepid.isin(g.KIC)]
 print('all crossmatch',len(g),'bitmasks',len(go),'nq',g.nq.value_counts().sort_index().to_dict())
 g['early']=g.st_quarters.astype(str).str.zfill(17).str[5:].str.count('1').eq(0)
 g['short']=g.nq<12
 g['status']=np.select([g.identical,g.hard<128,g.old<60,g.old<90,g.old<125],['prev','hard','blocked','near','moderate'],default='clear')
 g['usable']=(g.RUWE<=1.30)&(g.Ncomp.fillna(0.)==0)&(g.plx>6.*g.e_plx)&(g.GOF>.012)&(g.E_Rad/g.Rad<.18)&g.Rad.between(.12,1.24)&(g.nq>=1)&(g.noise>4)&(g.kepmag<17.5)&(g.dutycycle>.15)&(g.P>4.)&(g.hours>.5)&(g.prv<370)&((g.known>0)|(~g.tce))
 g['z16']=g.z1*1.6**2;g['z25']=g.z1*2.5**2
 g['z1x']=.82e6*(.0091577/g.Rad)**2/np.where(g.hours<2.,g.rrmscdpp01p5,np.where(g.hours<4.5,g.rrmscdpp03p0,g.rrmscdpp06p0))
 g.loc[g.hours<4.5,'z1']=g.z1x
 g['z16x']=g.z1*1.6**2;g['z25x']=g.z1*2.5**2
 g['plausible']=g.known.eq(0)|g['last'].lt(g.prv*.90)
 g['period_agree']=np.maximum(g.prv/g.dr25,g.dr25/g.prv)
 controls=readcat('koi.csv.gz')
 q=controls[(controls.koi_disposition=='CONFIRMED')&(controls.koi_period>75)&(controls.koi_prad<3.5)]
 print('Potential positive controls new',len(q[q.kepid.isin(g[(g.status=='clear')&g.usable].KIC)]))
 a=g[g.usable]
 for term,t in [('assigned',a[a.status=='prev']),('isolated',a[a.status=='clear']),('adjacent',a[a.status.isin(['near','moderate'])])]:
  for s,u in [('short',t[t.short]),('early',t[t.early]),('long',t[~t.short])]:
   print(term,s,len(u),'at least 3.5 sigma for R 1.6 and 2.5',sum(u.z16x>=3.5),sum(u.z25x>=3.5))
   print('  also N>=2,3,4,5 at 1.14p',[(j,int(sum((u.z16x>=3.5)&(u.events>=j))),int(sum((u.z25x>=3.5)&(u.events>=j))))for j in (2,3,4,5)])
 b=a[(a.status=='clear')&a.short&(a.z25x>=3.5)&(a.events>2.65)]
 print('short top',len(b),'n>=3 quarters',sum(b.nq>=3))
 cols='KIC nq Teff Rad prv events z16x z25x st_quarters last known RUWE kepmag'.split()
 print(b.nlargest(15,'z1')[cols].round(3).to_string(index=False))
 for l in ['clear','near','moderate']:
  d=a[(a.status==l)&a.early&(a.z25x>=3.5)].nlargest(7,'events')
  print(l,'early',len(d));print(d[cols].round(3).to_string(index=False))
 fields='KIC ra dec kepmag Teff Rad Mass lum Dist GOF E_Rad RUWE Ncomp tce koi known last st_quarters nq dutycycle dataspan available prv prg pmg pem dr25 P events hours z1 z16x z25x ptransit hard old peer early short period_agree plausible status'.split()
 a[(a.z25x>=3.5)&a.status.isin(['clear','near','moderate'])][fields].to_csv(D/'targetable.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':collect()
