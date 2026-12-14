"""Use GAVO Gaia DR3-lite as a contingency for ESA/AIP outage. No DR4 attributes inferred."""
from identity import *
def tap(tag,sql,cap=6000000):
 n='static/gavo_'+tag+'.csv'
 b=fetch(n,'https://dc.g-vo.org/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC='7500'),cap)
 if b:
  v=read(D/n)
  for a in v:a['ref_epoch']='2016.0';a['ipd_frac_multi_peak']='';a['phot_variable_best_class']=''
  return v
def gaia(meta):
 out={}
 # A 191 arcsec full peer census plus a wider bright-source and column contamination census.
 for i in range(0,len(meta),8):
  batch=meta[i:i+8]
  field=lambda s,r:f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{s['ra']},{s['dec']},{r}))"
  where=' OR '.join('('+field(s,.055)+' OR (phot_g_mean_mag<13 AND '+field(s,.07)+'))'for s in batch)
  columns='source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe'
  q=tap('field'+str(i),f'SELECT TOP 7000 {columns} FROM gaia.dr3lite WHERE '+where)
  if not q or len(q)>=7000:
   q=[]
   for ii in range(0,len(batch),3):
    where=' OR '.join('('+field(s,.055)+' OR (phot_g_mean_mag<13 AND '+field(s,.07)+'))'for s in batch[ii:ii+3])
    v=tap('sub'+str(i)+'_'+str(ii),f'SELECT TOP 7000 {columns} FROM gaia.dr3lite WHERE '+where)
    if not v or len(v)>=7000:raise ValueError(i,ii)
    q.extend(r for r in v if r['source_id']not in {j['source_id']for j in q})
  assert q
  for z in batch:
   target=[]
   for a in q:
    if not a['phot_g_mean_mag']:continue
    dt=2000.-float(a['ref_epoch'])
    x=(float(a['ra'])-float(z['ra']))*3600*math.cos(math.radians(float(a['dec'])))+float(a['pmra']or 0.)*dt/1000.
    y=(float(a['dec'])-float(z['dec']))*3600+float(a['pmdec']or 0.)*dt/1000.
    sep=math.hypot(x,y)
    if sep<191. or (sep<230. and float(a['phot_g_mean_mag'])<13.):target.append(dict(**a,sep=sep))
   out[z['KIC']]=sorted(target,key=lambda a:a['sep'])
 save(D/'cones3.json',out)
 print('cones',len(out),'of',len(meta))
if __name__=='__main__':
 assert sys.argv[1]=='gaia'
 (D/'static').mkdir(exist_ok=True)
 gaia(read(D/'pairs.csv'))
