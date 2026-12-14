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
def build_masks(keys):
 ko=[v for v in rows(D/'kois.csv')if v['kepid']in keys];ps=[v for v in rows(D/'ps.csv')if v['KIC']in keys]
 tabs=[v for v in rows(D/'tce.csv')if v['kepid']in keys]
 masks=[];ctrl=[]
 POSITIVE=[r["kepler_name"]for r in ko if r["koi_disposition"]=="CONFIRMED"and float(r["koi_period"])>1.65 and r["kepler_name"]]
 def record(k,label,src,p,e,hours):
  uncertainty=1.75 if k=="10793172"else 1.4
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
def build():
 import zipfile
 cal={int(v['q']):(float(v['start']),float(v['end']))for v in rows(D/'calendar.csv')}
 dates=rows(D/'dates.csv');obs=[v for v in rows(D/'headers.csv')if v['role']=='new_geometry']
 metadata=lambda n:{v['KIC']:v for v in rows(D/n)}
 aux=metadata('proposal.csv');info=metadata('metadata.csv');guard=metadata('guards.csv');sky=metadata('screen.csv');fit=read(D/'model.json')
 roles=[];roster=[]
 with zipfile.ZipFile(D/'ranges.zip')as arc:
  for a in dates:
   if not int(a['valid']):continue
   k=a['KIC'];x=info[k];y=aux[k];g=guard[k];s=sky[k];models=fit[k]
   tr=list(map(int,a['train'].split()));te=list(map(int,a['test'].split()))
   n=[j for j in obs if j['KIC']==k];samples={};f=[]
   for v in n:
    q=int(v['q'])
    h=json.loads(arc.read(f'{k}_{q:02d}.json'))
    samples[q]=h['headers'][1]['keywords']['NAXIS2']
    if q not in tr and q not in te:continue
    role='train'if q in tr else'test'
    f.append(dict(KIC=k,quarter=q,role=role,key=v['key'],expected=h['headers'][2]['start'],full_bytes=v['bytes'],etag=v['etag'],inventory=v['source']))
   den=sum(samples.values());s1=sum(samples[z]for z in tr);s2=sum(samples[z]for z in te)
   low=.93*min(z[0]for z in models.values());hi=1.04*max(z[1]for z in models.values())
   hi=min(hi,.515*(cal[max(tr)][1]-cal[min(tr)][0]),490.)
   if hi<=low:print('skip insufficient duration',k);continue
   e1=s1/den;e2=s2/den;z=float(s['z16'])
   fields={v:y[v]for v in ('rrmscdpp03p0','rrmscdpp06p0','dataspan','dutycycle','tm_designation')}
   fields.update({v:x[v]for v in ('GaiaDR3','kepmag','ra','dec')});fields['2MASS']=x['tmass']
   fields.update({v:g[v]for v in ('tess_flag','kepler','timing','other','adjacent','peer')})
   luminosity=float(s['R'])**2*(float(s['T'])/5772.)**4
   roster.append(dict(**s,**fields,L=luminosity,End=s['end'],pmin=low,pmax=hi,train=a['train'],test=a['test'],held=s2/(s1+s2),nq=len(f),pred16_train=z*math.sqrt(e1),pred16_test=z*math.sqrt(e2),tr_event=float(s['nev'])*e1,te_event=float(s['nev'])*e2))
   roles.extend(f)
 roster.sort(key=lambda v:(int(v['nknown'])>1,min(v['pred16_train']/8.,v['pred16_test']/4.2)),reverse=True)
 for i,r in enumerate(roster):r['index']=i+1
 save(D/'roster.csv',roster);save(D/'roles.csv.gz',roles);build_masks({r['KIC']for r in roster})
 print('allowed',len(roster),'roles',len(roles))
 for role in ('train','test'):
  x=[v for v in roles if v['role']==role];print(role,len(x),sum(v['expected']for v in x))
 for r in roster:print(r['KIC'],r['host'][:20],r['nq'],round(r['pred16_train'],1),round(r['pred16_test'],1),round(r['tr_event'],1),round(r['te_event'],1))
if __name__=='__main__':build()
