"""Static feasibility only. No aperture, header or measurement requests, no role transfers."""
from pathlib import Path
import csv,json,gzip,math,io,hashlib,itertools,collections
import numpy as np
from scipy.spatial import cKDTree
D=Path(__file__).resolve().parent;T=D.parent;P=T.parent;A=P/'astra-exoplanets/habitable-zone';B=T/'fallback'
def read(p):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:
  for x in csv.DictReader(line for line in f if not line.startswith('##')):yield x
def load(p):return json.loads(p.read_text())
def save(name,arr):
 if not arr:return
 o=io.StringIO();f=csv.DictWriter(o,list(arr[0]));f.writeheader();f.writerows(arr)
 b=o.getvalue().encode();(D/name).write_bytes(gzip.compress(b,mtime=0)if name.endswith('.gz')else b)
def xyz(q):
 x,y=np.radians(np.array(q).T)
 return np.column_stack((np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)))
def num(v):
 try:return float(v or 0.)
 except:return 0.
def small(x):
 try:return int(x)
 except:return -1
def main():
 hist=load(B/'history.json');veto=set(hist['blocked']);roster=[];marks=set()
 for stem in ('kepler','temper'):
  for v in read(A/stem/'roster.csv.gz'):roster.append(dict(v,survey=stem))
  for path in (A/stem).rglob('prospective.json'):marks.update(str(z['KIC'])for z in load(path)['targets'])
  marks.update(v.name for v in (P/(stem+'_reserved')).iterdir()if v.name.isdigit())
  for path in (A/stem).iterdir():
   if path.is_dir():marks.update(v.name for v in path.iterdir()if v.is_dir()and v.name.isdigit())
 assert len(set(q['KIC'] for q in roster))==len(roster)
 veto.update(marks);guard=load(B/'inventory.json')['guard']+['fallback/pairs.csv','fallback/field_guard.csv','remnant/field_guard.csv','relay/field_guard.csv','binary/field_guard.csv','resonance/metadata.csv','interior/metadata.csv']
 extra=[]
 for name in guard:
  for v in read(T/name):
   veto.update(v[col]for col in ('KIC','donor','peer')if v.get(col)and v[col].isdigit())
   veto.update(v.get('peers','').split())
   if num(v.get('ra'))>100 and num(v.get('dec'))>5:extra.append((num(v['ra']),num(v['dec'])))
 veto.update('4472818 5514383 7517261 7747457 7908367'.split())
 eb={v['#KIC'] for v in read(T/'eclipse/current.csv')}
 veto.update(eb)
 anchors=collections.defaultdict(list)
 for v in read(P/'refs/kepler/koi.csv.gz'):anchors[v['kepid']].append(v)
 tce=collections.defaultdict(list)
 for v in read(P/'refs/kepler/tce.csv.gz'):tce[v['kepid']].append(v)
 arch={v['KIC']for v in read(T/'interior/static/KeplerARCH_20231117.csv')}
 xyzcat={v['kepid']:(float(v['ra']),float(v['dec']),num(v['kepmag']),v['st_quarters'])for v in read(P/'refs/kepler/ks.csv.gz')if v['ra']and v['dec']}
 priorkeys=set(xyzcat)&(veto|set(anchors)|set(tce)|arch)
 keys=[v['KIC']for v in roster];gal=xyz([(num(v['ra']),num(v['dec']))for v in roster])
 allkeys=list(xyzcat);other=xyz([v[:2]for v in xyzcat.values()]);tree=cKDTree(other);ix={k:i for i,k in enumerate(allkeys)}
 allstars=cKDTree(gal);nearest,jj=allstars.query(gal,k=2)
 protected=cKDTree(xyz(extra+[xyzcat[k][:2]for k in sorted(veto)if k in xyzcat]))
 guardsep=protected.query(gal)[0]*206264.806
 tkeys=sorted(priorkeys);tc=cKDTree(xyz([xyzcat[k][:2]for k in tkeys]));sep,q=tc.query(gal,k=2)
 cand=[];fail=collections.Counter();moderate=collections.Counter();poly=collections.Counter()
 for idx,v in enumerate(roster):
  k=v['KIC'];p=v['survey'];known=[x for x in anchors[k] if x['koi_disposition'] in ('CONFIRMED','CANDIDATE')]
  m=len(known);dispo=any(x['koi_disposition']=='FALSE POSITIVE'for x in anchors[k]);c='multi'if m>=2 else'single'if m else'blank';t=(p,c)
  def rule(label):fail[p,c,label]+=1;return 1
  if k in veto or v['control']=='True' or k not in xyzcat:rule('assignment');continue
  if not m and (k in arch or tce[k] or anchors[k]):rule('reported');continue
  if m and (dispo or max(num(z['koi_prad'])for z in known)>13.):rule('EB or giant');continue
  if m and any(not any(abs(num(z['tce_period'])/num(u['koi_period'])-1.)<.0015 for u in known)for z in tce[k]):rule('extra TCE');continue
  mask=nearest[idx,1]*206264.806
  near=min((sep[idx,i]*206264.806 for i in range(2)if tkeys[q[idx,i]]!=k),default=1.e5)
  minsep=min(near,mask,guardsep[idx]);claims=(near<=182. or mask<=146.)
  if minsep<=125.:rule('geometry');continue
  if float(v['RUWE'])>=1.2 or float(v['GOF'])<.95 or num(v['E_Rad'])>.10*num(v['Rad'])or not 10.5<float(v['kepmag'])<16.5:rule('parameters');continue
  if len(v['train'].split())<9 or len(v['test'].split())<3 or not all(num(v['rrmscdpp'+u])>0 for u in ['01p5','03p0','06p0','12p0']):rule('windows');continue
  R=num(v['Rad']);T0=num(v['Teff']);P0=num(v['prv'])
  if R>.76 or T0>5050 or P0>129:rule('luminosity');continue
  tiers=('late' if R<=.49 and T0<=3900 and P0<47. else 'early'if R<=.58 and T0<=4100 and P0<=70 else 'warm')
  if not m and p=='kepler'and tiers=='late'and not claims:rule('other cuts only');continue
  neigh=tree.query_ball_point(gal[idx],r=175./206264.806)
  guardlist=[];overlap=0;bad=False;dmin=1.e6
  for j in neigh:
   n=allkeys[j]
   if n==k:continue
   u=xyzcat[n];dist=float(np.linalg.norm(gal[idx]-other[j])*206264.806);dmin=min(dmin,dist)
   Nguard=125. if n in veto else 0.
   # This is an exclusion envelope, not an assertion that any stamp lies inside it.
   exclusion=max(Nguard,28. if not u[2]or u[2]>=12 else 55. if u[2]>=11 else 110. if u[2]>=9 else 175.)
   if dist<=exclusion:bad=True
   if dist<125.:overlap+=1
   guardlist.append((n,round(dist,3),u[2],u[3],round(exclusion,3)))
  if bad:rule('claimed or bright neighbor');continue
  unknown=sum(1 for n,dd,km,st,ex in guardlist if not km or len(st)!=17)
  if unknown:rule('missing neighbor metadata');continue
  moderate[p,c,tiers]+=1
  dup=next((v for v in known if v['kepler_name']),{})
  rn=dict(KIC=k,survey=p,tier=tiers,category=c,nknown=m,label=dup.get('kepler_name','').split(' ')[0]if dup else (known[0]['kepoi_name']if known else''),alignment='narrow'if claims else'wide',near_earlier=guardsep[idx],near_prior=near,near_search=mask,nearest_other_KIC=dmin,adjacent=overlap,neighbors=json.dumps(guardlist,separators=(',',':')),periods=' '.join(x['koi_period']for x in known),confirmed=sum(1 for x in known if x['koi_disposition']=='CONFIRMED'))
  rn.update({a:v[a]for a in ('train','test','ra','dec','teff','Teff','Rad','Mass','lum','prv','pem','prg','pmg','td','z1','RUWE','GOF','dutycycle','dataspan','rrmscdpp01p5','rrmscdpp03p0','rrmscdpp06p0','rrmscdpp12p0','st_quarters','kepmag','tm_designation')})
  cand.append(rn)
 save('eligibility.csv.gz',cand)
 save('cuts.csv',[dict(survey=p,kind=c,reason=s,n=n) for (p,c,s),n in sorted(fail.items())])
 print('metadata',len(roster),len(xyzcat),len(veto),len(marks),'preliminary',len(cand))
 print('counts',moderate)
 for c in ('multi','single','blank'):
  print(c,collections.Counter((u['tier'],u['alignment'])for u in cand if u['category']==c))
 print('multi',[(u['KIC'],u['label'])for u in cand if u['category']=='multi'][:14])
if __name__=='__main__':main()
