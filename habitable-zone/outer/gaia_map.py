"""Small Gaia DR3 cone queries for TIC hosts lacking direct DR3 identifiers.
No epoch measurements or external photometry are used to establish matches.
"""
from tglc import *
import requests,urllib.parse
F=Path('gaia_map');F.mkdir(exist_ok=True)
def query(k,data):
 cones=['1=CONTAINS(POINT(\'ICRS\',ra,dec),CIRCLE(\'ICRS\',{:.8f},{:.8f},0.00138889))'.format(float(r['ra']),float(r['dec']))for r in data]
 q='SELECT source_id,ra,dec,pmra,pmdec FROM gaiadr3.gaia_source WHERE '+' OR '.join(cones)
 url='https://gea.esac.esa.int/tap-server/tap/sync?'+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
 f=F/f'cone_{k}.csv'
 if not f.exists():
  r=requests.get(url,timeout=(10,42))
  r.raise_for_status();assert b'source_id'in r.content[:140].lower(),r.text[:140]
  f.write_bytes(r.content)
  f.with_suffix('.json').write_text(json.dumps(dict(url=url,utc=fallback.utc(),sha256=fallback.digest(r.content)),indent=2))
 m=json.loads(f.with_suffix('.json').read_bytes())
 assert m['url']==url and fallback.digest(f.read_bytes())==m['sha256']
 return list(rows(f))
def separate(r,a):
 ra,dec=float(r['ra']),float(r['dec'])
 x=(float(a['ra'])-ra)*math.cos(math.radians(dec))*3600.0;y=(float(a['dec'])-dec)*3600.0
 pmx=float(a['pmra'] or 0.)*.016;pmy=float(a['pmdec']or 0.)*.016
 return min(math.hypot(x,y),math.hypot(x-pmx,y-pmy))
def get():
 keys={int(p.parent.name)for p in Path('observations').glob('*/*.absent')if int(p.stem)<=55 and not Path('supplemental',p.parent.name,p.with_suffix('.npz').name).exists()}
 keys-=set(int(r['tic'])for r in rows('tglc_plan_primary.csv'))
 targets=[r for r in rows('target_list.csv')if int(r['tic'])in keys]
 print('additional',len(targets),flush=True)
 out=[]
 for i in range(0,len(targets),10):
  g=targets[i:i+10]
  try:data=query(i,g)
  except Exception as e:print(type(e).__name__,str(e)[:100],flush=True);continue
  for r in g:
   ds=sorted((separate(r,a),a['source_id'])for a in data)
   if ds and ds[0][0]<1.0 and (len(ds)==1 or ds[1][0]>2.0):
    out.append(dict(tic=r['tic'],gaia=ds[0][1],offset_arcsec=ds[0][0]))
  print(i,'matches',len(out),'catalogue_sources',len(data),flush=True)
 if out:
  with open('additional_dr3.csv','w',newline='')as f:
   w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
if __name__=='__main__':get()
