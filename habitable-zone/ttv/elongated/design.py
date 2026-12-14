"""Registered seasonal partitions. No measured photometry or pixel data are read."""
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
def index(name):return {v['KIC']:v for v in rows(D/name)}
def build_masks(keys,ctrl):
 ko=[v for v in rows(D/'kois.csv')if v['kepid']in keys];ps=[v for v in rows(D/'ps.csv')if v['KIC']in keys]
 tabs=[v for v in rows(D/'tce.csv')if v['kepid']in keys]
 masks=[];control=[]
 def record(k,label,src,p,e,hours):
  assert p>0 and e>0 and hours>0
  masks.append(dict(kepid=k,label=label,source=src,period=p,epoch=e,hours=hours,halfwidth_days=(.75*hours+.3)/24.))
 for t in ko:
  k=t['kepid'];p,e,h=[float(t['koi_'+n])for n in ['period','time0bk','duration']]
  label=t['kepler_name']or t['kepoi_name']
  record(k,label,'KOI',p,e,h)
  if k in ctrl and label==ctrl[k]:control.append(t)
 for t in ps:
  k=t['KIC'];p=float(t['pl_orbper']);label=t['pl_name']
  if any(t['pl_name']==z['kepler_name']for z in ko):continue
  if any(k==r['kepid']and abs(p/r['period']-1.)<.002 for r in masks):continue
  record(k,label,'PS',p,float(t['pl_tranmid'])-2454833.,float(t['pl_trandur']))
 for t in tabs:
  k=t['kepid'];p,e,h=map(float,[t['tce_period'],t['tce_time0bk'],t['tce_duration']])
  if any(k==r['kepid']and abs(p/r['period']-1.)<.002 for r in masks):continue
  record(k,k+'-'+t['tce_plnt_num'],'TCE',p,e,h)
 assert len(control)==len(ctrl) and set(t['kepler_name']for t in control)==set(ctrl.values())
 save(D/'controls.csv',control);save(D/'masks.csv',masks)
 print(len(masks),'distinct public clocks, controls',len(ctrl))
def ctl_schedule(v,qs,dates):
 # Deliberately condition these retrospective checks on known event calendars.
 p,e=map(float,[v['koi_period'],v['koi_time0bk']])
 ne={}
 for j in qs:
  lo,hi=dates[j]
  ne[j]=max(0,1+math.floor((hi-.7-e)/p)-math.ceil((lo+.7-e)/p))
 rng=lambda g:sha(f"Calendar1 {v['KIC']} {g}".encode())
 seen=[j for j in qs if ne[j]];other=[j for j in qs if not ne[j]]
 assert len(seen)>=4
 # Long baseline with alternating stages, padding with empty quarters to match short coverage.
 need=min(6,len(seen));match=min(itertools.combinations(seen,need),key=lambda t:(-(t[-1]-t[0]),-len(set(j%4 for j in t)),rng(t)))
 a=[match[j]for j in ([0,3,5]if need==6 else [0,2,4]if need==5 else [0,3])]
 b=[j for j in match if j not in a]
 remain=sorted(other,key=rng)
 while (len(a)<5 or len(b)<4)and remain:
  if len(a)<5:a.append(remain.pop())
  elif len(b)<4:b.append(remain.pop())
 return sorted(a),sorted(b)
def select():
 m=index('metadata.csv');vet=index('vet.csv');g=index('shield.csv');x=index('full_quarters.csv')
 ids=index('identities.csv');model=read(D/'model.json')
 alerts=read(D/'gaia_lookup.json');known=read(D/'local.json')
 for t,batch in alerts.items():assert set(batch['success'])==set(batch['requested'])
 flags={e['KIC']for t in ['vari_eclipsing_binary','vari_planetary_transit','gaia_exoplanet_candidates']for e in alerts[t]['rows']}
 warn=[e for e in alerts['gaia_source']['rows']if e['rv_assumed_sb2'].lower()in ['true','1']or float(e['rv_renormalised_gof']or 0)>4.]
 flags.update(e['KIC']for e in warn)
 exclusions=read(D/'review.json')['reject'];flags.update(exclusions)
 times={int(t['q']):(float(t['start']),float(t['end']))for t in rows(D/'calendar.csv')}
 tested={r['KIC']:r for r in rows(D/'potential_controls.csv')[:12]}
 inventory={(r['KIC'],int(r['q'])):r for r in rows(D/'inventory.csv')}
 def ok(k):return k in vet and not vet[k]['flags'] and k not in flags
 controls=[k for k in tested if ok(k)][:6]
 science=[k for k in x if ok(k)and float(x[k]['weight'])>0 and int(x[k]['ntr'])>=2 and int(x[k]['nte'])>=2][:100]
 roles=[];roster=[];cal={}
 for i,k in enumerate(controls+science):
  v=vet[k];s=m[k];a=ids[k];m0=g[k];z=model[k]
  qs=sorted(map(int,v['qset'].split()))
  qrow=x[k]if k in science else tested[k]
  if k in controls:
   tr,te=ctl_schedule(qrow,qs,times);cal[k]=qrow['kepler_name']
   p0=float(qrow['koi_period']);low=.58*p0;high=2.*p0
  else:
   tr,te=[sorted(map(int,qrow[f].split()))for f in ['tr','te']]
   assert sorted(tr+te)==qs
   low=.93*min(o[0]for o in z.values())
   high=min(1.03*max(o[1]for o in z.values()),times[max(tr)][1]-times[min(tr)][0],540.)
  assert 3.<low<high and set(tr).isdisjoint(te) and set(tr+te)<=set(qs)
  bits=lambda y:' '.join(map(str,sorted(y)))
  pp={u:v[u]for u in ['T','R','M','L','P','End','flux','dG6','tess_flag']}
  ff={u:s[u]for u in ['ra','dec','ra16','dec16','pmra','pmdec','kepmag','G','ruwe','ipd','class4']}
  days_s=sum(times[q][1]-times[q][0]for q in qs)
  def rough(observed):
   p=1.14*float(v['P'])
   events=float(qrow['available'])*sum(times[q][1]-times[q][0]for q in observed)/days_s/p
   return .85*float(qrow['z1'])*1.6**2*math.sqrt(events)
  roster.append(dict(index=i+1,science=int(k in science),control=cal.get(k,''),**a,**ff,**pp,nknown=int(qrow['known']),last=qrow['last'],inmax=v['all_lo'],outmin=v['all_hi'],pmin=low,pmax=high,pred16_train=rough(tr),pred16_test=rough(te),train=bits(tr),test=bits(te),unused=bits(set(qs)-set(tr+te)),weight=qrow.get('weight',0.)))
  for q in sorted(tr+te):
   inv=inventory[(k,q)]
   roles.append(dict(KIC=k,quarter=q,role='train'if q in tr else'test',key=inv['key'],expected=inv['bytes'],etag=inv['etag'],inventory=inv['source']))
 save(D/'roster.csv',roster);save(D/'roles.csv.gz',roles);build_masks(set(controls+science),cal)
 print('Excluded by catalogs',len(flags),'controls',controls,'science',len(science),'TESS overlaps',sum(int(t['tess_flag'])for t in roster))
 for tag in ['train','test']:
  rr=[v for v in roles if v['role']==tag];print(tag,len(rr),sum(int(v['expected'])for v in rr))
 for key in ['weight','paired','triple','rock','small','rock3','small3','half_rock','half_small','nominal_rock','nominal_small']:
  print(key,sum(float(x[k][key])for k in science))
 print('Known',[(k,x[k]['known'])for k in science if int(x[k]['known'])])
 print('N16>=3.5',sum(float(x[k]['z16x'])>=3.5 for k in science))
if __name__=='__main__':select()
