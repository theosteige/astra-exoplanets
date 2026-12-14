"""Archive aggregate count queries only for bounded row-offset hypotheses."""
from mirror import *
def count(keys):
 known=set(table_rows())
 assert len(keys)==len(set(keys)) and all(query(k)for k in keys)
 assert not known.intersection(keys)
 q='SELECT SOURCE_ID,FLAG,COUNT(1) AS CNT FROM safcat.NGTS_LC_V2 WHERE SOURCE_ID IN ('+','.join(repr(k)for k in keys)+') GROUP BY SOURCE_ID,FLAG'
 assert all(s not in q for s in ['HJD','SYSFLUX','FLUX_ERR','*'])
 name='bits_'+sha(q.encode())[:14]
 b=client(name,URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=1500,QUERY=q))
 assert b.startswith(b'SOURCE_ID,FLAG,'),b[:140]
 a=pd.read_csv(io.BytesIO(b),dtype={'SOURCE_ID':str});a.columns=a.columns.str.upper()
 assert set(a.columns)=={'SOURCE_ID','FLAG','CNT'} and set(a.SOURCE_ID)<=set(keys) and len(a)<1300
 out={}
 for k in keys:
  f=a[a.SOURCE_ID==k];v=dict(flags=[[int(x.FLAG),int(x.CNT)]for x in f.itertuples()if np.isfinite(x.FLAG)])
  out[k]=dict(label=k,file=name,bits=bits(v),nrows=int(f.CNT.sum()),flags=sorted(v['flags']))
 return out
def run(name):
 assert __debug__ and verify()==H
 rows=load(MIR/(name+'.json'));stars=table(D/'roster.csv')
 tabs={};allrows={}
 for row in rows:
  f=row['field'];s=stars[row['index']-1];assert s['field']==f and s['key']==row['key']
  if f not in tabs:tabs[f]=field(f)
  x=tabs[f];d=(int(x.loc[row['probe']].idx)-int(x.loc[s['key']].idx))%len(x)
  assert 1<=d<=row['omitted'] and row['probe']not in table_rows()
  allrows.setdefault(row['probe'],[]).append(row)
 labels=sorted(allrows);out=[]
 for i in range(0,len(labels),7):
  results=count(labels[i:i+7])
  for k,w in results.items():
   for r in allrows[k]:
    st=stars[r['index']-1];ok=w['nrows']==int(st['NPTS_TOTAL']) and w['bits']==r['required_counts']
    out.append(dict(index=r['index'],desired=r['key'],**w,match=ok))
    print(r['index'],k,ok,w['bits'],r['required_counts'],flush=True)
 write(MIR/(name+'_bits.json'),(json.dumps(out,indent=1,allow_nan=False)+'\n').encode())
 print('Matches',sum(g['match']for g in out),'of',len(out),flush=True)
if __name__=='__main__':
 import sys
 run(sys.argv[1])
