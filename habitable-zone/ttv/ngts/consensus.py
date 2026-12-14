"""Compare both symmetric searches with local and same-field stress tests."""
from dealias import *
import stress
def chosen(st,base):
 original=block(st,base);alt=load(D/'dealiased'/(st['key']+'.json'))
 assert original['array']==alt['array']
 if st['role']=='control':return selected(st,base)
 vals=[]
 for k in ('dip','bright','dip_pair','bright_pair'):
  for label,src in [('primary',original),('dealiased',alt)]:
   seq=[(j+1,v)for j,v in enumerate(src[k])if v['HZ']and 0<v['Rp']<=2.65]
   for j,v in seq[:3]:
    vals.append(dict(segment=k,order=j,r=v,search=label))
 return vals
def double_score(st,paths,check):
 key=st['key'];data=data_for(st,paths);t,f,s=data
 results={};out=[]
 for plan in check['checks']:
  r=plan['r'];h=r['D'];p=r['P'];e=r['E'];k=plan['segment'];sg=-1 if k.startswith('bright')else 1
  if h not in results:
   org,z,w,beta=mapping(t,f,s,h);a,b,v,hint=adjust(org,z,w,h)
   results[h]=((org,z,w),(a,b,v),hint,beta)
  A,B,hint,beta=results[h]
  _,u,q,orig=basic_grid(A,p,e,sg);x,v,q2,alternative=basic_grid(B,p,e,sg)
  # Comparison of the fitted ephemeris in the same exact windows
  # removes the freedom to simply move to an unrelated local maximum.
  miss=abs(lag(p,t-e))<.35*h/24.
  groups=np.unique(np.rint((t[miss]-e)/p).astype('i4'))
  count=[]
  for j in groups:
   a=np.sum(abs(t-(e+j*p))<.35*h/24.)
   if a>.34*h*20:count.append(int(j))
  out.append(dict(**plan,primary_forced=orig,adjusted_forced=alternative,core_sampled=count,slopes=hint,scale=beta))
 return dict(check,checks=out)
def build(base):
 old=stress.selected
 try:stress.selected=chosen;res=stress.run(base)
 finally:stress.selected=old
 stars=table(D/'roster.csv')
 return [double_score(stars[v['index']-1],base,v)for v in res]
def ranking(data):
 stars=table(D/'roster.csv');out=[]
 for v in data:
  st=stars[v['index']-1]
  if st['role']=='control':continue
  for r in v['checks']:
   x=r['r'];oz=r['primary_forced'];cz=r['adjusted_forced'];L=r['alt_linear'];Q=r['alt_quad'];sch=r['schedule'];a=sch['daily']
   sc=[u['same_hour_excluding_trial']['z']or 0. for u in a];cc=[u['concentration']for u in a]
   zset=[u['z']or 0. for u in sch['same_field']];sh=[u['z']or 0. for u in sch['short_alias_extra']]
   alias=[m['z']or 0 for u in a for m in u['aliases']]
   vals=[oz['z']or 0.,cz['z']or 0.,L['z']or 0.,Q['z']or 0.]
   loo=min(oz['loo']or 0.,cz['loo']or 0.)
   # Descriptive ranking heuristic, not a detection significance or probability.
   rating=(.55*min(vals)+.25*sum(vals)/4.+.2*loo-.33*max(0.,max(sc)-1.5)-.2*max(0.,abs(L['odd_even']or 0.)-1.5)-.2*max(0.,max(zset,default=0.)-2))
   ratio=x['Rp']/2.4;sn=float(st['snTest24'])*ratio**2*(x['P']/(1.32*float(st['p_venus'])))**(-1./3.)
   out.append(dict(index=v['index'],key=v['key'],tic=st['tic'],source=v['status'],sign=r['segment'],search=r['search'],rank=r['order'],score=rating,power=sn,P=x['P'],E=x['E'],hours=x['D'],rEarth=x['Rp'],ppm=x['ppm'],n=oz['n'],core=len(r['core_sampled']),N_eff=oz.get('n_eff'),loo=loo,raw=vals[0],adjusted=vals[1],linear=vals[2],quadratic=vals[3],z_odd_even=L['odd_even'],z_secondary=sch['half_phase']['z'],max_samefield=max(zset,default=None),n_samefield=len(zset),max_daily_alias=max(alias,default=None),max_short_alias=max(sh,default=None),same_solar=sc[0],same_sidereal=sc[1],concentration=max(cc),width_ratio=r['width_ratio']))
 return pd.DataFrame(out).sort_values('score',ascending=False)
def main():
 v=argparse.ArgumentParser();v.add_argument('--base',type=Path,default=D);v.add_argument('--compare',action='store_true')
 a=v.parse_args();access();base=source_sets(a.base)
 assert all(availability(s,base)!='pending'for s in table_rows().values())
 res=build(base);rank=ranking(res)
 dest=D/'consensus.json';csv=D/'ranking.csv'
 buf=rank.to_csv(index=False,float_format='%.10g').encode()
 if a.compare:assert load(dest)==res and csv.read_bytes()==buf
 else:record(dest,res);save(csv,buf)
 print(rank[['index','sign','score','P','rEarth','power','n','raw','adjusted','quadratic']].head(6))
if __name__=='__main__':main()
