"""Second precise alias query, excluding sentinel Gaia tokens, with static Gaia DR4 data."""
from public import *
import math
def perstar(i):
 st=table(D/'roster.csv')[i-1];tid=st['tic'];folder=D/'literature'/tid;m.P=folder
 orig=load(folder/'screen.json')
 terms=list(dict.fromkeys([x for x in orig['aliases'] if not x.startswith('-99999')]+[s.strip()for s in orig['names'].split(',')]+[x['lookup']for x in load(D/'mirror/verified.json')if x['key']==st['key']]))
 q=' OR '.join('"'+s+'"'for s in terms)
 out=dict(terms=terms,key=st['key'])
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
  q=request(name,f'SELECT TOP 500 * FROM gaiadr4.{name} WHERE source_id IN ({ids})')
  out[name]=None if q is None else [{k:v for k,v in r.items()if k=='source_id'or'period'in k or 'frequency'in k} for r in q]
  print('gaia',tid,name,str(out[name])[:130],flush=True)
 m.save(folder/'supplement.json',out)
if __name__=='__main__':
 for i in [11,8]:perstar(i)
