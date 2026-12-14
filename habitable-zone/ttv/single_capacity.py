"""Potential single-clock verification coverage based on file keys and CDPP only."""
from single_prior import *
from availability import DATES,ET
from transit_power import CAL,day,estimates
def visit_catalogs():
 q=prepare()
 d=q.copy()
 xyzq=xyz(d.ra,d.dec)
 tree=cKDTree(xyzq)
 log={};info={}
 def match(key,q,ra,dec,ident,r=45):
  u=pd.DataFrame(q).dropna(subset=[ra,dec]);pos=xyz(u[ra].to_numpy(dtype=float),u[dec].to_numpy(dtype=float))
  dist,j=tree.query(pos); sep=2*np.arcsin(dist/2)*206264.806;res={}
  for i in np.where(sep<r)[0]:
   k=str(int(d.iloc[j[i]]['KIC']))
   res.setdefault(k,set()).add(str(u.iloc[i][ident]))
  log[key]=dict(n=len(u),within=r,hits={k:sorted(v)for k,v in res.items()},nearest=float(min(sep)))
  print(key,len(u),len(res),round(min(sep),2),res,flush=True)
 for inst in ('Nirspec','Niriss','Nircam','Miri'):
  p=Path('../outer/infr')/f'jwst_{inst}.json.gz';info[p.name]=digest(p)
  q=json.loads(gzip.decompress(p.read_bytes()))['data']
  match('JWST_'+inst,q,'targ_ra','targ_dec','visit_id')
 p=Path('../outer/kbridge/metadata/cheops_visits.json.gz')
 assert digest(p)==load(p.with_name('cheops_source.json'))['subset_sha256']
 info[p.name]=digest(p)
 match('CHEOPS',json.loads(gzip.decompress(p.read_bytes())),'ra_deg','dec_deg','visit_id')
 spitz={};bad=0
 for name,extra,start in [('extrasolarplanets',0,30),('spitzer_obslog',31,42)]:
  p=Path('../outer/infr')/(name+'.txt.gz')
  info[p.name]=digest(p); assert digest(p)==load(p.with_suffix('.json'))['gz_sha256']
  for row in gzip.decompress(p.read_bytes()).decode('latin-1').splitlines()[start:]:
   cols=row[53+extra:].split(maxsplit=6)
   if len(cols)<6 or not cols[1].startswith('irac'):continue
   try:
    hh,mm,ss=map(float,row[26:37].split(':'));y=row[39:51]
    dd,dm,ds=map(float,y.lstrip('+-').split(':'))
    spitz[cols[5]]=dict(ra=15*(hh+mm/60+ss/3600),dec=(-1 if y[0]=='-'else 1)*(dd+dm/60+ds/3600),key=cols[5],minutes=float(cols[2]))
   except ValueError:bad+=1
 match('Spitzer_IRAC',spitz.values(),'ra','dec','key',150)
 log['Spitzer_IRAC']['malformed']=bad
 save(Q/'observatories.json',dict(catalog_hashes=info,pointings=log))
 b=(P/'exoclock_planet_directory.html').read_bytes();assert sha(b)==load(P/'exoclock_planet_directory.html.meta.json')['sha256']
 folder=BeautifulSoup(b,'html.parser');cm={}
 for e in folder.select('a[href^="/database/planets/Kepler-"]'):
  name=e['href'].strip('/').split('/')[-1]
  if name not in set(d.kepler_name.str.replace(' ','')):continue
  cm[name]=[u.get_text(' ',strip=True)for u in e.find_parent('tr').find_all('td')[1:5]]
 print('ExoClock',cm)
 save(Q/'directory.json',dict(sha256=sha(b),counts=cm))
def kepler():
 metadata.P=Q
 data=[]
 for _,r in prepare().iterrows():
  ki=int(r.KIC);name=f'{ki:09d}';base=f'kepler/public/lightcurves/{name[:4]}/{name}/'
  assert not any(list(Path('../'+v).glob(f'*{ki}*'))for v in ['kepler_scan','kepler_fit','kepler_cache','kepler_reserved'])
  b=fetch(f'list_{ki}.xml','https://stpubdata.s3.amazonaws.com/',{'list-type':'2','prefix':base})
  if not b:continue
  root=ET.fromstring(b)
  keys={v.findtext('{*}Key'):int(v.findtext('{*}Size'))for v in root.findall('{*}Contents')}
  qmap={q:keys.get(base+'kplr'+name+'-'+DATES[q]+'_llc.fits') for q in range(13,18)}
  spans=[(day(start),day(end)+1.)for q,start,end in CAL if qmap[q]]
  def coverage(P):
   phi=1090.+(np.arange(257)+.5)*P/257
   alltimes=phi[:,None]+np.arange(0,442./P+1)*P
   return np.sum(np.logical_or.reduce([(alltimes>=a)&(alltimes<b)for a,b in spans]),axis=1)if spans else np.zeros_like(phi)
  results=[]
  for per in np.geomspace(1.005*r.P_in,.995*r.P_out,31):
   n=coverage(per);stats=estimates(r,per,1)
   results.append([np.mean(n),np.mean(n>=3),np.median(np.sqrt(n)*stats['z16']),np.median(np.sqrt(n)*stats['z25'])])
  m=np.array(results);centers=(r.koi_time0bk-67.)+np.arange(0,150)*r.koi_period
  nom=int(np.sum(np.logical_or.reduce([(centers>=a)&(centers<b)for a,b in spans])))if spans else 0
  z=dict(kic=ki,num=int(r.num),quarters=','.join(str(q)for q,v in qmap.items()if v),nominal_known=nom,expected_optimistic=np.mean(m[:,0]),fraction_three=np.mean(m[:,1]),z16_at_inner=m[0,2],z25_at_inner=m[0,3],median_z16=np.median(m[:,2]),median_z25=np.median(m[:,3]),source_sha256=sha(b))
  data.append(z);pd.DataFrame(data).to_csv(Q/'capacity.csv',index=False,float_format='%.9g')
  print(ki,z['quarters'],nom,round(z['median_z16'],2),round(z['median_z25'],2),flush=True)
if __name__=='__main__':visit_catalogs();kepler()
