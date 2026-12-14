"""Expand tags in the already queried ExoFOP pages. Accept only the recorded digests."""
def tags(obj,path=''):
 rows=[]
 if isinstance(obj,list):
  for n,x in enumerate(obj):rows+=tags(x,f'{path}/{n}')
 if isinstance(obj,dict):
  for k,v in obj.items():
   if k.lower().endswith(('tag','tags'))and v:rows.append(path+'/'+k)
   rows+=tags(v,path+'/'+k)
 return rows
from freeze import *
import priormeta as m
load=read
def audit(index):
 st=table(D/'roster.csv')[index-1];tid=st['tic'];folder=D/'literature'/tid;folder.mkdir(parents=True,exist_ok=True);m.P=folder
 aliases=[tid,'TIC '+tid,st['source_id'],st['name_2mass'],'J'+st['name_2mass']]
 rec=dict(tic=tid,key=st['source_id'],aliases=aliases,local=load(D/'prior.json')['hits'][st['source_id']]);flags=rec['status']={}
 def get(name,url,p=None):
  b=m.fetch(name,url,p,cap=4000000);flags[name]=bool(b)
  return b
 base=f'https://exofop.ipac.caltech.edu/tess/target.php?id={tid}'
 b=get('target.json',base+'&json')
 if b:
  doc=json.loads(b);assert str(doc['basic_info']['tic_id'])==tid
  rec.update(names=doc['basic_info']['star_names'],confirmed=bool(doc['basic_info'].get('confirmed_planets')),files=[{k:x.get(k)for k in ['ftype','fname','fdesc','ftag','fplname','ftoi']}for x in doc.get('files')or[]],fields={k:len(v or[])for k,v in doc.items()if k in ('planet_parameters','tois','ctois','stellar_companions','imaging','spectroscopy','time_series','files')or 'tag'in k or 'note'in k},raw_tags=tags(doc))
  print('JSON',tid,rec['names'],rec['fields'],rec['raw_tags'][:6],flush=True)
 b=get('target.html',base)
 if b:
  html=b.decode('utf-8-sig');rows={}
  for hit in re.finditer(r'var\s+rowData([0-9]*)\s*=\s*',html):
   k=hit[1]or'1';assert k not in rows
   rows[k]=json.JSONDecoder().raw_decode(html[hit.end():])[0]
  rec.update(grids={i:len(v or[])for i,v in rows.items()},ten_grids=set(rows)==set(map(str,range(1,11))),html_tags=tags(rows))
  print('HTML',tid,rec['grids'],rec['html_tags'],flush=True)
 nasa='https://exoplanetarchive.ipac.caltech.edu/TAP/sync';rec['nasa']={}
 for tag,q in [('toi',f'select tid,toi,pl_orbper from toi where tid={tid}'),('confirmed',f"select pl_name,pl_orbper,tic_id from ps where default_flag=1 and tic_id='TIC {tid}'")]:
  b=get(tag+'.csv',nasa,dict(query=q,format='csv'))
  if b and not b.startswith(b'<'):rec['nasa'][tag]=list(csv.DictReader(b.decode().splitlines()))
 print('NASA',tid,rec['nasa'],flush=True)
 m.save(folder/'screen.json',rec)

import math
def perstar(i):
 st=table(D/'roster.csv')[i-1];tid=st['tic'];folder=D/'literature'/tid;m.P=folder
 orig=load(folder/'screen.json')
 terms=list(dict.fromkeys([x for x in orig['aliases'] if not x.startswith('-99999')]+[s.strip()for s in orig['names'].split(',')]))
 q=' OR '.join('"'+s+'"'for s in terms)
 out=dict(terms=terms,key=st['source_id'])
 for key,url,p in [('datacite','https://api.datacite.org/dois',{'query':'('+q+')','page[size]':40}),('zenodo','https://zenodo.org/api/records',dict(q=q,size=25))]:
  b=m.fetch(key+'_clean.json',url,p,cap=4000000)
  if b:
   x=json.loads(b)
   if key=='datacite':out[key]=dict(n=x['meta']['total'],hits=[[v['id'],v['attributes']['titles'][0]['title']]for v in x['data']])
   else:out[key]=dict(n=x['hits']['total'],hits=[[v['id'],v['metadata']['title']]for v in x['hits']['hits']])
 print('Names',tid,terms,'clear',[(k,out.get(k,{}).get('n'))for k in ('datacite','zenodo')],flush=True)
 def request(name,sql):
  u='https://gea.esac.esa.int/tap-server/tap/sync'
  b=m.fetch(name+'.csv',u,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),cap=3_000_000)
  if not b or b.lstrip().startswith(b'<'):return None
  return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
 fields='source_id,ref_epoch,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,teff,ruwe,ipd_frac_multi_peak,phot_variable_flag,phot_variable_best_class'
 ra,dec=float(st['ra']),float(st['dec'])
 x=request('dr4',f"SELECT TOP 5000 {fields} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.8f},{dec:.8f},0.021))")
 if not x:m.save(folder/'supplement.json',out);return
 for r in x:r['sep']=round(math.hypot((float(r['ra'])-ra)*math.cos(math.radians(dec)),float(r['dec'])-dec)*3600,4)
 out['cone']=sorted(x,key=lambda r:r['sep']);ids=','.join(r['source_id']for r in x)
 print('CONE',tid,len(x),[(u['source_id'],u['sep'],u['phot_g_mean_mag'],u['ruwe'])for u in out['cone'][:4]],flush=True)
 for name in ('vari_eclipsing_binary','vari_planetary_transit','gaia_exoplanet_candidates','vari_rotation_modulation'):
  sql='source_id'if name=='vari_rotation_modulation'else '*'
  q=request(name,f'SELECT TOP 500 {sql} FROM gaiadr4.{name} WHERE source_id IN ({ids})')
  out[name]=None if q is None else [{k:v for k,v in r.items()if k=='source_id'or'period'in k or 'frequency'in k} for r in q]
  print('gaia',tid,name,str(out[name])[:130],flush=True)
 m.save(folder/'supplement.json',out)

if __name__=='__main__':
 for k in map(int,sys.argv[1:]):
  assert 1<=k<=200 and verify();audit(k);perstar(k)
