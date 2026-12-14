"""Drop nonstandard shortened quarters based on S3 inventory and refit all affected partitions."""
from calendar_power import *
def run():
 inv=pd.read_csv(D/'inventory.csv',dtype={'KIC':int,'q':int})
 x=pd.read_csv(D/'design.csv',dtype={'st_quarters':str})
 eligible=set(pd.read_csv(D/'pairs.csv').KIC)
 x=x[x.KIC.isin(eligible)].copy();out=[]
 for a in x.itertuples():
  keep=np.sort(inv[inv.KIC==a.KIC].q.values)-1;q=mask(a)
  if np.array_equal(keep,q):continue
  assert set(q)-set(keep)=={3}and set(keep)<=set(q)
  remaining=a.available*(S[keep].sum()/S[q].sum())
  bit=''.join('1'if j in keep else'0'for j in range(17))
  w=a._replace(available=remaining,nq=len(keep),st_quarters=bit,events=remaining/a.P)
  s=rank(w);s.update(st_quarters=bit,nq=len(keep),available=remaining,events=w.events)
  out.append(s)
  for k,v in s.items():x.loc[x.KIC==w.KIC,k]=v
  print(a.KIC,len(keep),s['tr'],'|',s['te'],round(s['paired'],3))
 x['weight']=(1.+(x.known>=1)*3.+(x.known>=2)*5.)*(.15*x.rock+.07*x.small)
 x=x.sort_values('weight',ascending=False)
 assert len(out)==9 and len(x)==172
 x.to_csv(D/'full_quarters.csv',index=False)
if __name__=='__main__':run()
