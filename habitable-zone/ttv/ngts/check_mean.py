"""Reduction-independent TAP means for exact signed stars, aggregated by flags."""
from association import *
def statistics(stars):
 assert __debug__ and verify()==H and all(table_rows()[s['key']]==s and query(s['key'])for s in stars)
 vals=','.join(repr(s['key']) for s in stars)
 q='SELECT SOURCE_ID,FLAG,COUNT(1) AS N_TOTAL,COUNT(SYSFLUX) AS N_F,AVG(SYSFLUX) AS F_MEAN FROM safcat.NGTS_LC_V2 WHERE SOURCE_ID IN ('+vals+') GROUP BY SOURCE_ID,FLAG'
 b=client(f'agn_{sha(q.encode())[:11]}',URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=2000,QUERY=q))
 assert b.startswith(b'SOURCE_ID,'),b[:130]
 a=pd.read_csv(io.BytesIO(b),dtype={'SOURCE_ID':'str'});a.columns=a.columns.str.upper()
 assert sorted(a.SOURCE_ID.unique())==sorted(s['key'] for s in stars)
 out=[]
 for s in stars:
  key=s['key'];w=a.loc[a.SOURCE_ID==key];assert w.N_TOTAL.sum()==int(s['NPTS_TOTAL'])
  nr=w.loc[w.FLAG==0];f=float(nr.F_MEAN.iloc[0])if len(nr)and np.isfinite(nr.F_MEAN.iloc[0])else None
  out.append(dict(index=int(s['index']),key=key,flag_0_count=int(nr.N_TOTAL.sum()),flag_0_flux_count=int(nr.N_F.sum()),mean=f,flags=[(int(z.FLAG),int(z.N_TOTAL))for z in w.itertuples()if np.isfinite(z.FLAG)]))
  print(s['index'],s['host'],f,out[-1]['flags'][:6],flush=True)
 return out
if __name__=='__main__':
 import sys
 a,b=map(int,sys.argv[1:]);assert 1<=a<=b<=187
 rows=table(D/'roster.csv')[a-1:b];out=[]
 for i in range(0,len(rows),7):out.extend(statistics(rows[i:i+7]))
 name=ROOT/f'means_{a}_{b}.json'
 if not name.exists():record(name,out)
