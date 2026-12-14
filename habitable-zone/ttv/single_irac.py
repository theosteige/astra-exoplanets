"""Compare archived IRAC visit logs against preexisting catalog ephemerides. No visit data retrieved."""
from single_prior import *
import numpy as np
from datetime import datetime
def run():
 k=load(Q/'observatories.json')['pointings']['Spitzer_IRAC']['hits']
 q=prepare();d=q.assign(P=q.koi_period,E=q.koi_time0bk-67.)
 links={v:int(z)for z,L in k.items()if int(z)in set(q.KIC)for v in L};out=[]
 for row in gzip.decompress(Path('../outer/infr/spitzer_obslog.txt.gz').read_bytes()).decode('latin-1').splitlines()[42:]:
  a=row[84:].split(maxsplit=6)
  if len(a)<6 or a[5]not in links:continue
  K=links[a[5]];name=row[:26].strip();v=q[q.KIC==K]
  t=datetime.fromisoformat(a[3]+'T'+a[4]);st=(t-datetime(2009,3,9,12)).total_seconds()/86400.;stop=st+float(a[2])/1440.
  rr=v.iloc[0];dist=np.hypot(15*sum(float(y)/60**i for i,y in enumerate(row[26:37].split(':')))-rr.ra,0)*np.cos(np.deg2rad(rr.dec))
  dec=sum(float(y)/60**i for i,y in enumerate(row[39:51].lstrip('+-').split(':')))
  sep=np.hypot(dist,dec-rr.dec)*3600
  for r in d[d.KIC==K].itertuples():
   p=r.P;E=r.E;N=round(((st+stop)/2-E)/p);mid=E+N*p
   out.append(dict(KIC=K,KOI=r.KOI,target=name,visit=a[5],minutes=float(a[2]),utc=a[3],sep=sep,start=st,stop=stop,forecast=mid,offset_hr=(mid-(st+stop)/2)*24,covered=bool(st<mid<stop)))
 t=pd.DataFrame(out)
 t.to_csv(Q/'irac_metadata.csv',index=False,float_format='%.10g')
 print(t[t.minutes>=120].sort_values('offset_hr',key=abs).drop_duplicates('visit')[['KIC','KOI','target','visit','minutes','sep','utc','offset_hr','covered']].round(2).to_string(index=False))
if __name__=='__main__':run()
