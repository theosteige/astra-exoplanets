"""Reconstruct the allocation from observed header cards and frozen catalog decisions."""
from freeze_headers import *
import math
SELECT={'12784248':('6 7 8','9'),'10273058':('2','3'),'5855479':('6 7','8'),'8611599':('6 7 8','9'),'5615394':('7 9','')}
REUSE=['8351704','5601258','7094486','10489206','10525049']
CROSS='5615394'
def develop(root=D):
 m=keyed(root/'metadata.csv');v=keyed(root/'vet.csv');g=load(root/'model.json')
 roll={(u['KIC'],u['q']):u for u in rows(root/'seasons.csv')}
 cat={(u['KIC'],u['q']):u for u in rows(root/'headers.csv')if u['role']=='new_geometry'}
 old=load(root/'prior_calendar.json')
 stars=[];rules=[]
 with zipfile.ZipFile(root/'ranges.zip')as h:
  for i,(k,(tr,te))in enumerate(SELECT.items(),1):
   r=m[k];a=v[k];m0=g[k]['gsp'];p,outer,t,R,M,L=m0
   assert not a['flags']and float(a['T'])==t and float(a['M'])==M and float(a['R'])==R
   assert not set(tr.split())&set(te.split())and set(tr.split())<=set(a['earlier_t'].split())and set(te.split())<=set(a['earlier_v'].split())
   if k!=CROSS:assert te==a['earlier_v']and tr==a['earlier_t']and not a['peer']
   else:
    j=a['peer'];assert j=='5529047'and not te and set(tr.split())<=set(old['earlier'][j]['train'].split())
   ntr=len(tr.split());nte=len(te.split())
   for role,vis in [('train',tr),('test',te)]:
    for q in vis.split():
     r0=cat[k,q];assert not roll[k,q]['reject']
     rec=json.loads(h.read(f'{k}_{int(q):02d}.json'));assert rec['row']==r0
     n=rec['headers'][2]['start'];assert 0<n<int(r0['bytes'])
     rules.append(dict(KIC=k,quarter=q,role=role,key=r0['key'],expected=n,full_bytes=r0['bytes'],etag=r0['etag'],inventory=r0['source']))
   est=float(a['t16'])*math.sqrt(ntr/len(a['earlier_t'].split()))
   pred=float(a['v16'])if nte else ''
   lo=min(w[0]for w in g[k].values());hi=max(w[1]for w in g[k].values())
   stars.append(dict(index=i,KIC=k,TIC=r['TIC'],GaiaDR3=r['GaiaDR3'],dr4=r['source_id'],tm_designation=r['tm'],ra=r['ra'],dec=r['dec'],G=r['G'],kepmag=r['kepmag'],T=t,R=R,M=M,L=L,P=p,End=outer,inmax=a['all_lo'],outmin=a['all_hi'],pmin=lo,pmax=hi,cdpp=a['noise'],P0=a['P0'],pred16_train=est,pred16_test=pred,train=tr,test=te,peer=a['peer'],tess_flag=a['tess_flag'],route='cross_survey'if k==CROSS else'kepler_only'))
 return stars,rules
def held():
 r=D.parent/'short/portable';s=load(r/'short_manifest.json');f=s['files']
 for name in ['control_clocks.csv','controls.csv']:
  assert digest(r/name)==f[name]
 cat=keyed(r/'controls.csv');a=[];m=[]
 assert digest(D/'control_clocks.csv')==f['control_clocks.csv']
 (D/'cal_data').mkdir()
 for i,k in enumerate(REUSE,1):
  q=cat[k];assert set(q['quarter_subset'].split())<set(q['full_train'].split())
  u=[z for z in rows(D/'control_clocks.csv')if z['kepid']==k]
  assert len([z for z in u if z['recover']=='True'])==1
  for z in u:
   m.append(dict(kepid=k,label=z['kepler_name'],source='old KOI control',period=z['koi_period'],epoch=z['koi_time0bk'],hours=z['koi_duration'],halfwidth_days=float(z['koi_duration'])*.78/24+.02))
  for ext in ['json','npz']:
   path=f'cal_data/{k}.'+ext;assert digest(r/path)==f[path]
   with (D/path).open('xb')as fd:fd.write((r/path).read_bytes())
  item=load(D/f'cal_data/{k}.json');assert item['product']==f[f'cal_data/{k}.npz'] and item['allocation']==s['allocation']
  qs=[str(z['q'])for z in item['sources']];assert len(qs)==4 and q['quarter_subset']==' '.join(qs)
  a.append(dict(**q,index=-i,tag=q['name'].replace(' ','_'),first=' '.join(qs[:-1]),last=qs[-1],pmin=max(3.,.62*float(q['P'])),pmax=1.9*float(q['P']),manifest=digest(r/'short_manifest.json'),retro=s['allocation'],raw=f[f'cal_data/{k}.npz'],record=f[f'cal_data/{k}.json']))
 table(D/'masks.csv',m);table(D/'controls.csv',a)
def fallback():
 f=D.parent.parent/'ffi';k=CROSS;g=keyed(D/'metadata.csv')[k]['GaiaDR3']
 def match(p):
  with gzip.open(p,'rt')if p.suffix=='.gz'else p.open()as h:return [u for u in csv.DictReader(h)if u['source_id']==g]
 z=match(f/'cohort.csv');assert len(z)==1
 y=match(f/'sectors.csv.gz');assert len(y)==9
 receipts={p.name:digest(p)for p in [f/'cohort.csv',f/'sectors.csv.gz',D.parent/'ffi_footprint.csv']}
 assert not match(D.parent/'ffi_footprint.csv')
 assert [v['source']for v in load(D/'shield.json')['overlaps'][k]]==['PROJECT/ffi/cohort.csv']
 save(D/'tess_geometry.json',dict(source=g,T=float(z[0]['tmag']),files=receipts,projection=y,approved_observations=0))
if __name__=='__main__':
 t,b=develop();table(D/'roster.csv',t)
 buf=io.StringIO();wr=csv.DictWriter(buf,fieldnames=list(b[0]));wr.writeheader();wr.writerows(b)
 with (D/'roles.csv.gz').open('xb')as f:f.write(gzip.compress(buf.getvalue().encode(),mtime=0))
 print(len(t),Counter(v['role']for v in b),sum(v['expected']for v in b if v['role']=='train'))
 held();fallback()
