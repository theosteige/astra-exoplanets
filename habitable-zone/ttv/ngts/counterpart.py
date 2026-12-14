"""Static source-catalog consistency check. No new light curves or timestamps."""
from association import *
import math
from identity import associations
def candidates(rows):
 for i in range(0,len(rows),7):
  group=rows[i:i+7];terms=[]
  for st in group:
   n=int(st['total']);k=int(st['valid']);a=st['reduced_flux']
   terms.append(f'(NPTS_TOTAL={n} AND NPTS>={k-4} AND NPTS<={k+max(30,int(.0005*n))} AND FLUX_MEAN BETWEEN {a*.978:.7f} AND {a*1.022:.7f})')
  q='SELECT SOURCE_ID,RA_NGTS,DEC_NGTS,NGTS_MAG,FLUX_MEAN,FLUX_RMS,NPTS,NPTS_TOTAL,TWOMASS_ID FROM safcat.NGTS_SOURCE_CAT_V2 WHERE '+' OR '.join(terms)
  name=f"match{group[0]['index']:03}_{sha(q.encode())[:8]}"
  b=client(name,URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=12000,QUERY=q))
  assert b.startswith(b'SOURCE_ID'),b[:180]
  a=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False)
  assert len(a)<12000
  for st in group:
   irow=[]
   for x in a.to_dict('records'):
    if int(x['NPTS_TOTAL'])!=st['total']:continue
    eps=float(x['FLUX_MEAN'])/st['reduced_flux']-1.;dn=int(x['NPTS'])-st['valid']
    if abs(eps)>.022 or dn < -4 or dn>max(30,int(.0005*st['total'])):continue
    dx=3600*(float(x['RA_NGTS'])-st['ra'])*math.cos(math.radians(st['dec']));dy=3600*(float(x['DEC_NGTS'])-st['dec'])
    irow.append(dict(source=x['SOURCE_ID'],name_2mass=x['TWOMASS_ID'],f_err=round(eps,6),dn=dn,sep_arcsec=round(math.hypot(dx,dy),2),rms=float(x['FLUX_RMS'])))
   irow.sort(key=lambda v:abs(v['dn'])+abs(v['f_err'])*1200)
   print(st['index'],st['host']or st['field'],len(irow),str(irow[:1])[:161],flush=True)
   yield dict(index=st['index'],source=st['key'],status=st['status'],file=name,candidates=irow)
def run(first,last):
 assert verify()==H
 stars=table(D/'roster.csv')
 rows=associations(D/'reduced')[first-1:last]
 for v in rows:
  s=stars[v['index']-1];assert s['key']==v['key']
  v.update(total=int(s['NPTS_TOTAL']),ra=float(s['RA_NGTS']),dec=float(s['DEC_NGTS']))
 out=list(candidates([v for v in rows if v['status']!='missing']))
 path=ROOT/f'crossmatch{first}_{last}.json'
 if path.exists():assert load(path)==out
 else:record(path,out)
if __name__=='__main__':
 import sys
 run(*map(int,sys.argv[1:]))
