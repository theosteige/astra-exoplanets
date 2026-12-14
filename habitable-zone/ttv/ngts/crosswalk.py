"""Match only official metadata. Distinguish exact valid counts from missing measurements."""
from flags import *
def merge():
 a=table(D/'roster.csv');b=table(D/'identity.csv')
 sums={v['index']:v for z in ('1_7','8_187')for v in load(ROOT/f'means_{z}.json')}
 checks={v['index']:v for z in ('1_7','8_187')for v in load(ROOT/f'flagmatch_{z}.json')}
 fields={}
 for i in range(1,188):
  st=a[i-1];v=checks[i];r=b[i-1];m=sums[i]
  assert st['key']==r['key']==m['key']==v['key'] and sum(n for f,n in m['flags'])==int(st['NPTS_TOTAL'])
  miss=m['flag_0_count']-m['flag_0_flux_count']
  v.update(available=m['flag_0_flux_count'],nul=miss,mean=m['mean'],role=st['role'],status=r['status'])
  if not v['matches']and miss:
   tab=None
   if v['file'] not in fields:
    fields[v['file']]=pd.read_csv(io.BytesIO(gzip.decompress((ROOT/(v['file']+'.gz')).read_bytes())),dtype=str,keep_default_na=False)
   tab=fields[v['file']];c=next(z for z in table(ROOT/'checks.csv')if z['SOURCE_ID']==st['key'])
   for g in tab.to_dict('records'):
    if g['NPTS_TOTAL']!=st['NPTS_TOTAL']or [int(g[f'FLAG_CNT_{z}'])for z in range(5)]!=v['flag_counts']:continue
    dx=float(g['CCDX'])-float(c['CCDX']);dy=float(g['CCDY'])-float(c['CCDY']);x=float(g['FLUX_MEAN'])
    v['matches'].append(dict(key=g['SOURCE_ID'],dx=round(dx,3),dy=round(dy,3),flux=x,ratio=m['mean']/x if m['mean']and x else None,dn=int(g['NPTS'])-(v['npts']-miss)))
  med=float(r['reduced_flux'])if r['reduced_flux']else None
  v.update(median=med)
  for g in v['matches']:g['median_ratio']=med/g['flux']if med and g['flux']else None
  v['matches'].sort(key=lambda g:abs(g['median_ratio']-1)if g['median_ratio']else 999.)
  v['bit_pass']=v['official_counts']==v['flag_counts']
  v['num_pass']=v['npts']-miss==v['official_npts']
  v['aligned']=v['bit_pass']and v['num_pass']and v['status']=='consistent'
 return list(checks.values())
if __name__=='__main__':
 from collections import Counter
 rows=merge();p=ROOT/'crosswalk.json'
 if p.exists():assert load(p)==rows
 else:record(p,rows)
 print(Counter((v['bit_pass'],v['status'],v['num_pass'])for v in rows),Counter(len(v['matches'])for v in rows if not v['bit_pass']))
 from layout import compare
 compare([v for v in rows if not v['bit_pass']])
