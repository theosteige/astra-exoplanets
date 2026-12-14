"""Freeze discovery and test campaigns for the late-K and catalog rescue pilot."""
from latek_candidates import *
from rank_k2 import bounds
from collections import Counter
import math
def select():
 stars={r['epic']:r for r in csv.DictReader((BASE/'tic.csv').open())}
 dist={r['epic']:r for r in csv.DictReader((BASE/'guard_reports.csv').open())}
 count=Counter();out=[];used=set()
 for x in csv.DictReader((BASE/'potential.csv').open()):
  e=x['epic'];h=dist[e]
  if h['excluded']=='True':count['guard']+=1;continue
  u=stars.get(e)
  if not u:count['no TIC']+=1;continue
  k=x['tid'];g=u['GAIA'];assert k==u['ID']
  if (u['TWOMASS']and u['TWOMASS']not in x['tm_name'])or not g or g in used or u['duplicate_id']or u['disposition']:
   count['identity']+=1;continue
  if u['lumclass']!='DWARF' or float(u['contratio']or 0.)>.5:count['classification']+=1;continue
  R,M,T=[float(u[v]or 0.)for v in ('rad','mass','Teff')]
  if not(.075<R<=.88 and .075<M<=.95 and 2450.<T<=5000.):count['stellar']+=1;continue
  L=float(u['lum']or R**2*(T/5772.)**4)
  if L<=0.:count['stellar']+=1;continue
  ps=[365.256*(L/s)**.75/M**.5 for s in bounds(T)]
  tri=x['all']=='5 16 18';m=float(x['mag'])
  allowed=(ps[0]<=150. and tri)or (ps[0]<=72. and not tri)
  if not allowed:count['period']+=1;continue
  v=x['all'].split()
  assert len(v)>1 and (len(v)==2 or tri) and v[0]!='16'
  train='5 18'if tri else v[0];test='16'if tri else v[1]
  if test=='11':test='111 112'
  if test=='10':test='102'
  h=1.815*R*(ps[1]/M)**(1./3.)
  dep=1.e6/(109.076*R)**2
  z=dep/math.hypot(75.,105.*10**(.243*(m-12.)))*math.sqrt(h/.49*68*len(train.split())/ps[1])
  if z<1.2 and not tri:count['sensitivity']+=1;continue
  out.append(dict(epic=e,tid=k,Gaia=g,tm_name=x['tm_name'],ra=x['ra'],dec=x['dec'],all=x['all'],train=train,test=test,
   t=T,r=R,mass=M,lum=L,mag=m,tmag=u['Tmag'],blend=u['contratio'],d=u['d'],prv=ps[0],prg=ps[1],pmg=ps[2],pem=ps[3],
   dur_h=h,depth1=dep,pmin=max(2.,ps[0]*.76),pmax=min(ps[-1]*1.15,210. if tri else 76.),snr1=z,
   score=math.log(z)+.85*tri+.85*(ps[0]<40)+.5*(R<.55)))
  used.add(g)
 out.sort(key=lambda v:-v['score'])
 # If two new targets are very close, keep the higher-priority one only.
 keep=[];ids=set();x=sph(pd.DataFrame(out),'ra','dec');tree=cKDTree(x)
 for j,v in enumerate(out):
  if j in ids:count['self-pair']+=1;continue
  ids.update(tree.query_ball_point(x[j],np.deg2rad(105/3600.)));keep.append(v)
 return keep,count
def freeze():
 rows,reject=select();p=BASE/'split.json';b=pd.DataFrame(rows).to_csv(index=False,lineterminator='\n').encode()
 pin(BASE/'sample.csv',b)
 f=['sample.csv','metadata.json','tic.csv','tic_sources.json','guard_reports.csv','guard_inputs.json','potential.csv']
 names={k:sha((BASE/k).read_bytes())for k in f}
 if not p.exists():
  doc=dict(utc=stamp(),targets=len(rows),files=names,excluded=reject,policy='Among distinct repeat K2 visits, C5+C18 train with C16 reserved if all three exist. Otherwise the earliest visit trains and other campaigns are held. No TESS or other validation archive photometry. The shift of some catalogued M dwarfs into this late-K extension reflects revised TIC priors. Controls use only original discovery campaigns from the parent search.')
  write(p,(json.dumps(doc,indent=2,sort_keys=True)+'\n').encode())
 else:assert json.loads(p.read_bytes())['files']==names
 print(sha(p.read_bytes()),len(rows),'stars',sum(len(r['train'].split())for r in rows),'campaigns',Counter(r['all']for r in rows),reject)
if __name__=='__main__':freeze()
