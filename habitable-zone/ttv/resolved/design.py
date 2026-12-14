"""Build complete quarter split from file keys, time spans and catalog properties only."""
from pathlib import Path
import csv,io,gzip,itertools,math,hashlib,json
D=Path(__file__).resolve().parent
sha=lambda p:hashlib.sha256(p).hexdigest()
read=lambda p:json.loads(Path(p).read_text())
digest=lambda p:sha(p.read_bytes())
def rows(p):
 with (gzip.open(p,'rt')if p.suffix=='.gz'else p.open())as f:return list(csv.DictReader(f))
def save(p,seq):
 a=io.StringIO();w=csv.DictWriter(a,fieldnames=list(seq[0]));w.writeheader();w.writerows(seq)
 b=a.getvalue().encode();p.write_bytes(gzip.compress(b,mtime=0)if p.suffix=='.gz'else b)
VETO={'12268917','4367854','8330511','8844940','4047631'}
POSITIVE=['Kepler-378 b','Kepler-378 c','Kepler-1350 b','Kepler-224 e','Kepler-80 b','Kepler-1651 b','Kepler-1749 b']
def split(k,table,sn):
 q={int(v['quarter']):int(v['bytes'])for v in table}
 n=len(q);qs=sorted(q);assert len(q)>=3
 need=max(1,min(n-2,round(n*(.39 if sn>15 else .355))))
 total=sum(q.values());desired=.395 if sn>15 else .35
 # Hold internal quarters to tighten interpolation. Balance the temporal thirds,
 # spacecraft roll and available cadence proxy. Keep every season represented
 # in training where possible, with a deterministic hash for tie breaking.
 def rank(h):
  frac=sum(q[a]for a in h)/total
  nheld=len(set(a%4 for a in h));ntrain=len(set(a%4 for a in qs if a not in h))
  adjacent=sum(1 for t in h if t+1 in h)
  spans=len(set(int(3*qs.index(j)/n)for j in h))
  d=abs(frac-desired)+.02*adjacent-.033*nheld-.055*ntrain-.032*spans
  return round(d,10),sha(repr((k,h,'Resolved1')).encode())
 hold=min(itertools.combinations(qs[1:-1],need),key=rank)
 pct=sum(q[a]for a in hold)/total
 return ' '.join(str(j)for j in qs if j not in hold),' '.join(map(str,hold)),pct
def build_masks(keys):
 ko=[v for v in rows(D/'kois.csv')if v['kepid']in keys];ps=[v for v in rows(D/'ps.csv')if v['KIC']in keys]
 tabs=[v for v in rows(D/'tce.csv')if v['kepid']in keys]
 masks=[];ctrl=[]
 def record(k,label,src,p,e,hours):
  # Widen windows in the strongly interacting Kepler-80 chain.
  uncertainty=1.4 if k!='4852528'else 2.45
  masks.append(dict(kepid=k,label=label,source=src,period=p,epoch=e,hours=hours,halfwidth_days=(.5*hours*uncertainty+.26)/24.))
 for t in ko:
  k=t['kepid'];p,e,h=[float(t['koi_'+n])for n in ['period','time0bk','duration']]
  label=t['kepler_name']or t['kepoi_name']
  record(k,label,'KOI',p,e,h)
  if label in POSITIVE:ctrl.append(t)
 for t in ps:
  k=t['KIC'];p=float(t['pl_orbper']);label=t['pl_name']
  if any(t['pl_name']==z['kepler_name']for z in ko):continue
  record(k,label,'PS',p,float(t['pl_tranmid'])-2454833.,float(t['pl_trandur']))
 for t in tabs:
  k=t['kepid'];p,e,h=map(float,[t['tce_period'],t['tce_time0bk'],t['tce_duration']])
  if any(k==r['kepid']and abs(p/r['period']-1.)<.002 for r in masks):continue
  record(k,k+'-'+t['tce_plnt_num'],'TCE',p,e,h)
 assert len(ctrl)==len(POSITIVE)and set(t['kepler_name']for t in ctrl)==set(POSITIVE)
 save(D/'controls.csv',sorted(ctrl,key=lambda t:POSITIVE.index(t['kepler_name'])))
 save(D/'masks.csv',masks)
 print(len(masks),'distinct public clocks, controls',len(ctrl))
def run():
 times={int(v['q']):(float(v['start']),float(v['end']))for v in rows(D/'calendar.csv')}
 data=rows(D/'inventory.csv');st={v['KIC']:v for v in rows(D/'identities.csv')};fit=read(D/'model.json')
 guard={v['KIC']:v for v in rows(D/'guards.csv')};catalog=read(D/'gaia_lookup.json')
 assert all(len(r['success'])==len(r['requested'])for r in catalog.values())
 assert VETO=={'4047631'}|{v['KIC']for v in catalog['vari_eclipsing_binary']['rows']}
 assert not catalog['vari_planetary_transit']['rows']and not catalog['gaia_exoplanet_candidates']['rows']
 a=[];roles=[]
 for q in rows(D/'pool.csv'):
  k=q['KIC']
  if k in VETO:continue
  g=guard[k];x=st[k];assert not int(g['conflict'])
  items=[v for v in data if v['KIC']==k]
  sn=float(q['z16']);train,test,f=split(k,items,sn)
  tr=list(map(int,train.split()));te=list(map(int,test.split()))
  lo=.925*min(z[0]for z in fit[k].values());hi=1.035*max(z[1]for z in fit[k].values())
  hi=min(hi,(times[max(tr)][1]-times[min(tr)][0])*.51,490.)
  assert lo<hi and 3<=lo and set(tr+te)==set(map(int,q['ti'].split(',')))
  xtra={u:x[u]for u in ('GaiaDR3','2MASS','tm_designation','kepmag','rrmscdpp03p0','rrmscdpp06p0','dataspan','dutycycle')}
  L=float(q['R'])**2*(float(q['T'])/5772.)**4
  a.append(dict(**q,**xtra,L=L,End=q['end'],pmin=lo,pmax=hi,train=train,test=test,hold_fraction=f,pred16_train=sn*math.sqrt(1.-f),pred16_test=sn*math.sqrt(f),kepler=g['kepler'],timing=g['timing'],other=g['other'],peer=g['peer']))
  for j in items:
   role='train'if int(j['quarter'])in tr else'test'
   roles.append(dict(KIC=k,quarter=j['quarter'],role=role,key=j['key'],expected=j['bytes'],inventory=j['inventory']))
 a.sort(key=lambda v:(int(v['nknown'])>=2,int(v['nknown'])>0,v['grade']=='A',float(v['z16'])),reverse=True)
 for i,q in enumerate(a):q['index']=i+1
 save(D/'roster.csv',a);save(D/'roles.csv.gz',roles);build_masks({r['KIC']for r in a})
 print('Assignment',len(a),'targets',len(roles),'quarters','TESS direction flags',sum(int(r['tess_flag'])for r in a))
 for role in ['train','test']:
  z=[r for r in roles if r['role']==role];print(role,len(z),sum(int(v['expected'])for v in z))
 print('rough above both proxy gates',sum(r['pred16_train']>=8 and r['pred16_test']>=5 for r in a))
if __name__=='__main__':run()
