"""Disjoint short-visit Kepler split from object keys and aggregate metadata only."""
from pathlib import Path
import json,csv,math,gzip,io,itertools,hashlib
from collections import Counter
D=Path(__file__).resolve().parent
TT=D.parent;S=TT.parent;REF=S/'refs/kepler'
def rows(p):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:return list(csv.DictReader(f))
def save(p,arr):
 b=io.StringIO();w=csv.DictWriter(b,fieldnames=list(arr[0]));w.writeheader();w.writerows(arr)
 z=b.getvalue().encode();p.write_bytes(gzip.compress(z,mtime=0)if p.name.endswith('.gz')else z)
def read(p):return json.loads(p.read_text())
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def split(st,keys):
 # Endpoint discovery clocks bracket the test. Mid-quarter holds limit long extrapolation.
 k=st['KIC'];sizes={int(a['quarter']):int(a['bytes'])for a in keys};n=len(sizes)
 assert n>=3
 qs=sorted(sizes);free=qs[1:-1];tot=sum(sizes.values())
 expct=float(st['dataspan'])*float(st['dutycycle'])/float(st['testp'])
 cover=expct*sum(sizes[q]for q in [min(qs),max(qs)])/tot
 strong=float(st['sn'])>=14. and cover>=5.
 h=1 if n==3 or (n==4 and not strong)else 2 if n<=6 else 3
 target=.44 if strong else .335
 def loss(q):
  rat=sum(sizes[j]for j in q)/tot
  return (abs(rat-target)+.04*(h-len(set(a%4 for a in q)))+.024*sum(a+1 in q for a in q),hashlib.sha256(str((k,q)).encode()).hexdigest())
 hold=set(min(itertools.combinations(free,h),key=loss));assert hold
 enc=lambda z:' '.join(map(str,sorted(z)))
 ratio=sum(sizes[j]for j in hold)/tot
 return hold,dict(train=enc(set(qs)-hold),test=enc(hold),missing=enc(set(map(int,st['ti'].split(',')))-set(qs)),hold_fraction=f'{ratio:.6f}',pred16_train=f"{float(st['sn'])*math.sqrt(1.-ratio):.4f}",pred16_test=f"{float(st['sn'])*math.sqrt(ratio):.4f}",predNtrain=f'{expct*(1.-ratio):.4f}',predNtest=f'{expct*ratio:.4f}')
def cone(r,field,alternate):
 g=field[0];a=alternate or {}
 assert g['source_id']==(r['GaiaDR3']or a['dr4'])
 if alternate:
  assert a['GAIA']==a['dr4']and a['KIC']==r['KIC']and a['sep2000']<.05
  r.update({'TIC':a['TIC'],'2MASS':'J'+a['2MASS'],'Gmag':g['phot_g_mean_mag']})
 assert float(g['sep'])<4.2
 def pos(v):
  y=2011.5-float(v['ref_epoch']);s=math.cos(math.radians(float(v['dec'])))
  return float(v['ra'])+float(v['pmra']or 0)*y/3.6e6/s,float(v['dec'])+float(v['pmdec']or 0)*y/3.6e6
 x,y=pos(g);c=math.cos(math.radians(y));mag=float(g['phot_g_mean_mag'])
 x0=x-11.5*float(g['pmra']or 0)/3.6e6/c;y0=y-11.5*float(g['pmdec']or 0)/3.6e6
 offset=3600*math.hypot((float(r['ra'])-x0)*c,float(r['dec'])-y0)
 if offset>.55:print('offset',r['KIC'],round(offset,3))
 sep=[]
 for v in field[1:]:
  a,b=pos(v);dist=3600.*math.hypot((a-x)*c,b-y)
  dm=float(v['phot_g_mean_mag'])-mag
  sep.append((dist,10.**(-.4*dm)))
 frac=lambda lim:round(sum(v for d,v in sep if d<lim),6)
 return dict(dr4=g['source_id'],ra11=f'{x:.9f}',dec11=f'{y:.9f}',xid='TIC2MASS'if alternate else 'DR3',offset00=round(offset,4),pm_origin=g.get('pm_from','dr4'),class4=g['phot_variable_best_class'],teff4=g['teff'],ruwe4=g['ruwe'],ipd4=g['ipd_frac_multi_peak'],nearest4=round(min((d for d,v in sep),default=20.),6),flux4=frac(4.),flux8=frac(8.),flux12=frac(12.))
def run():
 from motion import fields
 stars=rows(D/'metadata.csv');field=fields();alt={t['KIC']:t for t in read(D/'known_ids.json')}
 g={q['KIC']:q for q in rows(D/'guards.csv')}
 data=rows(D/'inventory.csv');out=[];roles=[]
 for r in stars:
  k=r['KIC'];survey=g[k]
  if int(survey['conflict'])or k=='8837541':continue
  sky=cone(r,field[k],alt.get(k))
  sub=[t for t in data if t['KIC']==k]
  skip,obs=split(r,sub)
  score=(1.+int(r['nknown']))*float(r['priority'])/(1.+sky['flux8'])**1.15
  pmin=max(3.,.79*float(r['P']));pmax=min(420.,1.15*float(r['End']))
  out.append(dict(index=0,**r,**sky,**{t:v for t,v in survey.items()if t!='KIC'},**obs,pmin=round(pmin,7),pmax=round(pmax,7),score=round(score,10)))
  roles.extend(dict(KIC=k,quarter=t['quarter'],role='test'if int(t['quarter'])in skip else 'train',key=t['key'],expected=t['bytes'],inventory=t['header_sha256'])for t in sub)
 out.sort(key=lambda o:(-o['score'],o['KIC']))
 for i,o in enumerate(out,1):o['index']=i
 save(D/'roster.csv',out);save(D/'roles.csv.gz',roles)
 ids={o['KIC']for o in out}
 known=[v for v in rows(REF/'koi.csv.gz')if v['kepid']in ids]
 assert len(known)==1 and known[0]['kepid']=='5868793'
 save(D/'published.csv',[dict(v,recover=False)for v in known])
 alerts=[v for v in rows(REF/'tce.csv.gz')if v['kepid']in ids]
 save(D/'alerts.csv',alerts)
 print('science',len(ids),'quarters',len(roles),'TESS-only vicinity',sum(int(o['tess_flag'])for o in out),'known',len(known),'alerts',len(alerts))
 for tag in ['train','test']:
  q=[v for v in roles if v['role']==tag];print(tag,len(q),sum(int(v['expected'])for v in q),Counter(len(o[tag].split())for o in out))
 print('Published',known)
 print('Fractions',min(float(o['hold_fraction'])for o in out),max(float(o['hold_fraction'])for o in out))
 print('Within nominal detection for 1.6',sum(float(o['pred16_train'])>=8 and float(o['pred16_test'])>=5 for o in out))
 print('Timing guards',min(float(o['kepler'])for o in out),min(float(o['timing'])for o in out),min(float(o['other'])for o in out))
 print('Stellar',Counter(o['class4']for o in out),sum(o['flux4']>=.1 for o in out),sum(o['flux8']>=.1 for o in out))
 print('No hidden measurements used.')
if __name__=='__main__':run()
