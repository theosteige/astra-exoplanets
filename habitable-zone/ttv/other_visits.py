"""Availability checks on public pointing metadata, without requesting exposures."""
from census import *
def run():
 d=pd.read_csv('sample.csv').drop_duplicates('KIC')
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
 save(P/'observatories.json',dict(catalog_hashes=info,pointings=log))
 for n in [2529,1422,3444,1596,1426,904,886]:
  w=d[d.num.eq(n)].iloc[0]
  columns='obs_collection,target_name,s_ra,s_dec,t_min,t_max,t_exptime,filters,proposal_id,obs_id'
  filters=[dict(paramName='obs_collection',values=['HST']),dict(paramName='s_ra',values=[dict(min=w.ra-.05,max=w.ra+.05)]),dict(paramName='s_dec',values=[dict(min=w.dec-.04,max=w.dec+.04)])]
  req=dict(service='Mast.Caom.Filtered',params=dict(columns=columns,filters=filters),format='json',page=1,pagesize=1000)
  raw=fetch(f'hst_{n}.json','https://mast.stsci.edu/api/v0/invoke',params={'request':json.dumps(req,separators=(',',':'))},cap=4_000_000)
  if not raw:continue
  u=json.loads(raw)
  if u.get('status')!='COMPLETE':print(n,str(u)[:105]);continue
  v=u.get('data')or[]
  log['HST_'+str(n)]=dict(n=len(v),programs=list({str(a.get('proposal_id',''))for a in v}),max_exposure_s=max([float(a.get('t_exptime')or 0)for a in v]or[0]))
  print('hst',n,log['HST_'+str(n)],flush=True)
 save(P/'observatories.json',dict(catalog_hashes=info,pointings=log))
if __name__=='__main__':run()
