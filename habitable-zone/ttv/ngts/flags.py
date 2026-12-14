"""Cross-check the five official flag totals and valid count via metadata alone."""
from association import *
def bits(x):
 return [sum(n for f,n in x['flags'] if f&(1<<d))for d in range(5)]
def good(x):
 return sum(n for f,n in x['flags'] if (f&15)==0)
def get(rows):
 a=table(D/'roster.csv');catalog={v['SOURCE_ID']:v for v in table(ROOT/'checks.csv')}
 for i in range(0,len(rows),10):
  batch=rows[i:i+10];terms=[]
  for x in batch:
   c=catalog[x['key']];f=bits(x)
   terms.append(f"(NPTS_TOTAL={int(c['NPTS_TOTAL'])} AND FLAG_CNT_3={f[3]} AND FLAG_CNT_2={f[2]} AND FLAG_CNT_4={f[4]})")
  q='SELECT SOURCE_ID,RA_NGTS,DEC_NGTS,FLUX_MEAN,CCDX,CCDY,NPTS,NPTS_TOTAL,FLAG_CNT_0,FLAG_CNT_1,FLAG_CNT_2,FLAG_CNT_3,FLAG_CNT_4 FROM safcat.NGTS_SOURCE_CAT_V2 WHERE '+' OR '.join(terms)
  name=f"flagx{batch[0]['index']:03}_{sha(q.encode())[:8]}"
  b=client(name,URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=10000,QUERY=q))
  assert b.startswith(b'SOURCE_ID,'),b[:150]
  tab=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False)
  assert len(tab)<10000
  for x in batch:
   c=catalog[x['key']];f=bits(x);k=good(x);matches=[];star=a[x['index']-1];assert star['key']==x['key']
   for s in tab.to_dict('records'):
    if s['NPTS_TOTAL']!=c['NPTS_TOTAL']or [int(s[f'FLAG_CNT_{z}'])for z in range(5)]!=f or int(s['NPTS'])!=k:continue
    dx=float(s['CCDX'])-float(c['CCDX']);dy=float(s['CCDY'])-float(c['CCDY'])
    flux=float(s['FLUX_MEAN']);ratio=x['mean']/flux if x['mean']and flux else None
    matches.append(dict(key=s['SOURCE_ID'],dx=round(dx,3),dy=round(dy,3),flux=flux,ratio=ratio))
   matches.sort(key=lambda w:abs(w['ratio']-1.)if w['ratio']else 999.)
   print(x['index'],star['host']or star['field'],len(matches),str(matches[:1])[:131],flush=True)
   yield dict(index=x['index'],key=x['key'],field=star['field'],flag_counts=f,official_counts=[int(c[f'FLAG_CNT_{z}'])for z in range(5)],npts=k,official_npts=int(c['NPTS']),file=name,matches=matches)
if __name__=='__main__':
 import sys
 i=sys.argv[1];j=load(ROOT/f'means_{i}.json');v=list(get(j));name=ROOT/f'flagmatch_{i}.json'
 if name.exists():assert load(name)==v
 else:record(name,v)
