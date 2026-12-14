"""Infer a local monotone row displacement from the measured count fingerprints."""
from aggregate import *
import csv,gzip
def structs():
 stars=table(D/'roster.csv');s={x['SOURCE_ID']:int(x['sources'])for x in npts}
 layout={};seen=[];links=[]
 for v in load(ROOT/'crosswalk.json'):
  if v['bit_pass']:continue
  sky=v['field']
  if sky not in layout:layout[sky]=field(sky)
  m=layout[sky];i=int(m.loc[v['key']].idx);l=len(m);extras=s[v['key']]-l
  pos=[]
  with gzip.open(ROOT/(v['file']+'.gz'),'rt')as file:
   for g in csv.DictReader(file):
    other=g['SOURCE_ID']
    if other not in m.index or [int(g[f'FLAG_CNT_{n}'])for n in range(5)]!=v['flag_counts']:continue
    obj=m.loc[other];gap=(i-int(obj.idx))%l
    nr=int(g['NPTS'])-(v['npts']-v['nul']);rat=v['median']/float(g['FLUX_MEAN'])
    near=1<=gap<=extras and nr==0 and abs(rat-1.)<.03
    seen.append(dict(index=v['index'],label=v['key'],field=sky,key=other,ra=float(obj.RA_NGTS),dec=float(obj.DEC_NGTS),raw_sources=s[v['key']],released_sources=l,offset=gap,quality_count_diff=nr,possible=near,median_ratio=rat))
    if near:pos.append((gap,other))
  if not pos:print('No estimate',v['index'],flush=True);continue
  gap,other=min(pos)
  row=dict(index=v['index'],key=v['key'],field=sky,physical=other,idx=i,nfield=l,omitted=extras,observed_offset=gap,alternatives=pos,probe=m.index[(i+gap)%l],label_ra=float(m.iloc[(i+gap)%l].RA_NGTS),label_dec=float(m.iloc[(i+gap)%l].DEC_NGTS),required_counts=v['official_counts'])
  links.append(row)
 return seen,links,layout
def all_probes():
 rows=[];seen=set()
 for pat in ['probes_bits.json','inc*_bits.json']:
  for p in sorted(MIR.glob(pat)):
   for z in load(p):
    assert (z['index'],z['label'])not in seen
    seen.add((z['index'],z['label']));rows.append(z)
 return rows
def make(cycle):
 seen,links,layout=structs()
 write(MIR/'all_guard.csv',pd.DataFrame(seen).to_csv(index=False,float_format='%.11f').encode())
 data=audit(seen,links)
 write(MIR/'all_tail19.json',(json.dumps(data,indent=1,allow_nan=False)+'\n').encode())
 print(data,'directions',len(links))
 prior=all_probes();hits=[g for g in prior if g['match']]
 nmiss=0;out=[]
 for row in links:
  v=row['index'];m=layout[row['field']]
  if any(g['match']and g['index']==v for g in prior):continue
  nmiss+=1
  k=row['idx'];d=row['observed_offset'];upper=min(row['omitted'],d+8)
  done=set(g['label']for g in prior)
  for dg in range(d,upper+1):
   c=m.iloc[(k+dg)%len(m)]
   if c.name in done or c.name in table_rows():continue
   out.append(dict(row,probe=c.name,label_ra=float(c.RA_NGTS),label_dec=float(c.DEC_NGTS),applied_offset=dg));break
 print('cycle',cycle,'nmiss',nmiss,'new',len(out),'IDs',[z['index']for z in out])
 if out:write(MIR/f'inc{cycle}.json',(json.dumps(out,indent=1,allow_nan=False)+'\n').encode())
 return out
if __name__=='__main__':
 import sys
 a=int(sys.argv[1]);new=make(a)
 if new:run('inc'+str(a))
