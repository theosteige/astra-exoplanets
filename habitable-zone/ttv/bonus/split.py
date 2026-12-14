"""Build a deterministic all-metadata exposure roster from the archived local snapshots.

Run in an empty working copy of ttv/bonus alongside its parent reference files.
A signed allocation prevents replacement.
"""
from pathlib import Path
import hashlib,json,gzip,math,io,csv,itertools,re
from public_meta import priority,sep
from assess_meta import D,readcat
from power import metadata
SALT='KB26 non-primary R1 20261214'
def sha(v):return hashlib.sha256(v).hexdigest()
def obj(p):return json.loads((D/p).read_text())
def write(p,data):(D/p).write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')
def rows(p):return list(csv.DictReader((D/p).open()))
def put(p,data):
 out=io.StringIO();w=csv.DictWriter(out,list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)
 b=out.getvalue().encode()
 if p.endswith('.gz'):b=gzip.compress(b,mtime=0)
 (D/p).write_bytes(b)
def choose(k,qs,duration):
 n=len(qs);nr=max(3,round(.35*n));total=sum(duration[q]for q in qs)
 assert n-nr>=5 and n==len(set(qs))
 def score(t):
  d=set(qs)-set(t);v=set(t)
  value= -10.*abs(sum(duration[q]for q in v)/total-.350)-.45*sum(1 for j in v if j+1 in v)
  value+=.55*len({j%4 for j in v})+.23*len({j%4 for j in d})+.22*(max(t)-min(t))/(max(qs)-min(qs))
  u=int(sha((SALT+repr((k,t))).encode())[:12],16)/16**12
  return value+.36*u
 return set(max(itertools.combinations(sorted(qs)[1:-1],nr),key=score))
def risk(r):
 k=r['KIC'];s=rows('surveys/ps1_'+k+'.csv')
 f=[]
 for p in s:
  d=sep(r,dict(ra=p['ramean'],dec=p['decmean']),2012.)
  if d<4.:f.append([round(d,4),p['objid'],p['ndetections'],p['imeanpsfmag']])
 z=rows('surveys/ztf_'+k+'.csv');u=[v for v in z if sep(r,v,2021.)<1. and v['medmagerr']and float(v['medmagerr'])>0]
 z2=sum(float(v['ngoodobsrel'])/(.921*float(v['medmagerr']))**2 for v in u)
 z1=math.sqrt(z2*.8*float(r['nomdur'])/(24.*float(r['greenhouse'])))*(.0091577/float(r['R']))**2
 return dict(ps1_within4=sorted(f),ztf_within1=[v['oid']for v in u],ztf_ngood=sum(int(v['ngoodobsrel'])for v in u),ztf_25_z=round(z1*6.25,3))
def make():
 assert not (D/'allocation.json').exists()
 aliases={r['ID']:r for r in rows('tic_aliases.csv')}
 src=priority();ctrl=rows('control_choices.csv');ks=readcat('ks.csv.gz').set_index('kepid')
 assert not any(obj('local.json')['hits'].values())and not any(obj('local.json')['dr25'].values())
 published=readcat('koi.csv.gz');published=published[published.kepid.isin([int(r['KIC'])for r in ctrl])]
 published.sort_values(['kepid','koi_period']).to_csv(D/'published.csv',index=False)
 cal={q:float(a[1]-a[0])for q,a in metadata().items()}
 write('calendar.json',cal)
 # Header-only receipts are deposited separately from any target data.
 entries={}
 for p in (D/'heads').glob('*.json'):
  hd=obj(p);entries[(str(int(p.stem.split('-')[-1])),0)]=hd
 for x in obj('apex_manifest.json'):
  g,q=re.search(r'gaia-edr3-(\d+)-q(\d+)_',x['dataURI']).groups()
  hd=obj('ap_heads/'+str(x['obsID'])+'.json')
  assert hd['url'].endswith(x['dataURI'].split('HLSP/')[1])and str(x['size'])==hd['metadata']['Content-Length']
  assert (g,int(q))not in entries
  entries[(g,int(q))]=hd
 from collections import Counter
 ss={};records=[];roles=[];risks={};coords={}
 controls={r['KIC']for r in ctrl}
 bg={r['kic']:r for r in csv.DictReader(gzip.open(D/'red.csv.gz','rt'))if r['kic']in (set(aliases)|controls)}
 fields='KIC TIC source_id dr4 gaia2 tmass survey category ra dec donor mask nq R M Te venus greenhouse maxgreen mars rv rg mg_orbit em pmin pmax Rlim cdpp3 g pfrac crowd nearest4 f8_new f_weighted ruwe4 prior_distance ps1_extra'.split()
 for r in ctrl:
  k=r['KIC'];m=bg[k];host=ks.loc[int(k)];assert m['tpf_org']==k and m['gaia_designation']==r['gaia_designation']
  r.update(source_id=r['gaia_designation'].split()[-1],survey='background',category='control',donor=k,mask='0'+m['psf_avail'][1:],nq='17',
   R=host.radius,M=host.mass,Te=host.teff,pmin=4.,pmax=150.,cdpp3=host.rrmscdpp03p0,g=m['phot_g_mean_mag'],pfrac=m['psffrac'],crowd=m['crowdsap'])
 for r in src:
  k=r['KIC'];t=aliases[k];assert all(r[z]=='True'for z in ['clear4','no_known','fresh'])
  risks[k]=risk(r)
  r.update(category='strict' if r['secure4']=='True' else 'extension',TIC=t['TIC'],gaia2=t['GAIA'],tmass=t['2MASS'],
   pmin=.75*min(float(r['venus']),float(r['rv'])),pmax=min(320.,1.16*max(float(r['mars']),float(r['em']))),
   ps1_extra=max(0,len(risks[k]['ps1_within4'])-1))
 for r in ctrl+sorted(src,key=lambda x:(x['category']!='strict',float(x['Rlim']))):
  k=r['KIC'];g=r['source_id'];target={f:r.get(f,'')for f in fields};m=r['mask'];ap=r['survey']=='apex';assert len(m)==18 and m[0]=='0'
  if not ap:
   assert bg[k]['gaia_designation'].split()[-1]==g and bg[k]['tpf_org']==r['donor']
   mask='0'+''.join('1'if x==y=='1'else'0'for x,y in zip(bg[k]['psf_avail'][1:],bg[k]['psf_fraction_flag'][1:]))
   assert m==mask,(k,m,mask)
  coords[k]=[r]
  if not ap and k!=r['donor']:
   c=ks.loc[int(r['donor'])];coords[k].append(dict(ra=c.ra,dec=c.dec))
  qs=[q for q,a in enumerate(m)if a=='1'];assert len(qs)==int(r['nq'])
  test=choose(k,qs,cal)
  target.update(group=k,train=' '.join(str(q)for q in qs if q not in test),test=' '.join(map(str,sorted(test))))
  records.append(target)
  for q in qs:
   a=entries[g,q]if ap else entries[k,0]
   assert a['method']=='HEAD' and a['status']==200 and a['metadata']['Accept-Ranges']=='bytes'
   m=a['metadata'];key=k+('-q%02d'%q if ap else '')
   ss[key]=a
   roles.append(dict(KIC=k,source_id=g,quarter=q,role='test' if q in test else 'train',key=key,expected=int(m['Content-Length']),etag=m['ETag'],url=a['url']))
 gaps=[(min(sep(i,j,2011.)for i in coords[k]for j in coords[l]),k,l)for k,l in itertools.combinations(coords,2)]
 print('Closest',min(gaps));assert min(gaps)[0]>120.
 write('heads.json',ss);write('aggregate.json',risks)
 put('roster.csv',records);put('roles.csv.gz',roles)
 print('Data',len(records),len(ss),len(roles),Counter(t['category']for t in records))
 for group in ['strict','extension','control']:
  t={v['KIC']for v in records if v['category']==group}
  print(group,Counter(v['role']for v in roles if v['KIC']in t))
 print('PS1 risk',sum(v['ps1_extra']>0 for v in records if v['category']!='control'),'ZTF z upper',max(x['ztf_25_z']for x in risks.values()))
 files=list(map(lambda p:D/p,['opportunity.csv','modern.csv','apex_manifest.json','mstars.fits','apex.fits','red.csv.gz','early.csv.gz','study.csv.gz','apex_quarters.csv','apex_red.csv','ks_cdpp.csv','url_index.zip','bkg-text.md','apex-text.md','../frontier/receipts.jsonl.gz']))
 for group in ['astro','modern','surveys']:
  files+=sorted((D/group).glob('*.csv'))
 write('sources.json',{str(p.relative_to(D)):dict(bytes=p.stat().st_size,sha256=sha(p.read_bytes()))for p in files})
if __name__=='__main__':make()
