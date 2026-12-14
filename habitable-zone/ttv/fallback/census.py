"""Static roster census only. Parent dates and Berger + DR25 scalar data, no flux."""
from pathlib import Path
from collections import Counter
import sys,math,os,csv,hashlib,gzip,json,io
from scipy.spatial import cKDTree
import numpy as np
D=Path(__file__).resolve().parent;T=D.parent;S=T.parent;A=S/'astra-exoplanets/habitable-zone'
sys.path.insert(0,str(T/'remnant'))
from assignment import read,assigned
def xyz(tab):
 a=np.radians([float(x['ra'])for x in tab])
 b=np.radians([float(x['dec'])for x in tab])
 return np.column_stack((np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)))
def save(name,items):
 f=io.StringIO()
 w=csv.DictWriter(f,list(items[0]));w.writeheader();w.writerows(items)
 data=f.getvalue().encode()
 if name.endswith('.gz'):data=gzip.compress(data,mtime=0)
 (D/name).write_bytes(data)
def main():
 original=read(A/'kepler/roster.csv.gz')
 allrows=original+read(A/'temper/roster.csv.gz')
 reject=assigned()
 guard=['sample.csv','singles/roster.csv','frontier/roster.csv','bonus/roster.csv','side/roster.csv','short/metadata.csv','resolved/metadata.csv','eclipse/guard.csv','gap/metadata.csv','gap/proposal.csv','opal/metadata.csv','elongated/metadata.csv','resonance/metadata.csv','interior/metadata.csv','wide/identity.csv','companion/identity.csv','binary/pairs.csv','relay/proposal.csv','remnant/proposal.csv']
 for name in guard:
  for v in read(T/name):
   reject.update(str(v[c])for c in ['KIC','donor','peer']if v.get(c))
   reject.update(v.get('peers','').split())
 reject.update('4472818 5514383 7517261 7747457 7908367'.split())
 anchors={v['kepid']for k in ['tce','koi']for v in read(S/f'refs/kepler/{k}.csv.gz')}
 anchors.update(v['KIC']for v in read(T/'interior/static/KeplerARCH_20231117.csv'))
 reject.update(anchors)
 points=xyz(allrows)
 nsep=cKDTree(points).query(points[:len(original)],k=2)[0][:,1]*206264.806
 allk={v['kepid']:dict(ra=v['ra'],dec=v['dec'],m=v['kepmag']) for v in read(S/'refs/kepler/ks.csv.gz')if v['ra']and v['dec']}
 close={k:allk[k]for k in reject if k in allk}
 sep=cKDTree(xyz(close.values())).query(points[:len(original)])[0]*206264.806
 ck=cKDTree(xyz(allk.values())).query(points[:len(original)],k=2)[0][:,1]*206264.806
 eligible=[];counts=Counter()
 for j,v in enumerate(original):
  k=v['KIC']
  reasons=['catalog_or_assignment'if k in reject or v['control']!='False'or int(v['nknown'])else'',
   'geometry'if sep[j]<=182 or nsep[j]<=146 or ck[j]<19 else'',
   'parameters'if float(v['RUWE'])>=1.2 or float(v['GOF'])<.95 or float(v['Rad'])>.49 or float(v['E_Rad'])>.10*float(v['Rad'])or float(v['Teff'])>3900 or not 10.5<float(v['kepmag'])<16.5 else'',
   'windows'if len(v['test'].split())<3 or len(v['train'].split())<10 else'',
   'measure'if float(v['prv'])>=47 or not all(v['rrmscdpp'+u]for u in ['01p5','03p0','06p0','12p0'])else'']
  if any(reasons):counts[next(r for r in reasons if r)]+=1;continue
  eligible.append(dict(**v,near_active=sep[j],near_other=nsep[j],near_kic=ck[j],cached=int((S/'kepler_cache'/(k+'.npz')).is_file())))
 print(len(original),counts,len(eligible))
 report=[]
 for lo,hi in [(0,25),(25,35),(35,47),(0,47)]:
  z=[v for v in eligible if lo<=float(v['prv'])<hi]
  a=[sum(float(v['z1'])>q for v in z)for q in [2.,3.,4.,5.,6.,10.]]
  live=sum(x['cached'] for x in z)
  print(lo,hi,len(z),'cache',live,a)
  report.append(dict(lo=lo,hi=hi,n=len(z),cache=live,z=a))
 save('metadata.csv.gz',eligible)
 (D/'inventory.json').write_text(json.dumps(dict(excluded=counts,guard=guard,report=report,eligible=len(eligible)),indent=1)+'\n')
if __name__=='__main__':main()
