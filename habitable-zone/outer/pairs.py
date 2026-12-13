"""Exploratory two-event sensitivity search. A single pair does not determine a period.
Retain only clocks with adequate phase coverage on unexamined stars. No test data access here.
"""
from native import *
import acquire, lock_batch as LB
import math,collections,ast
def selection():
 a=pd.read_csv('ranked.csv')
 return a[(a.n==2)&(a.test>0)&(a.worst>=4.50)&(a.rp<=2.70)&a.dr.between(.45,1.45)&(a.uniform>.8)&(a.chi<4.)&a.match.isna()&~a.tic.isin(LB.EXCLUDED|set(LB.CONTROL))]
def get():
 q=selection();ids=set(q.loc[q['mode']=='cache','tic'])
 stars,g=acquire.loadplan();g=g[g.tic.isin(ids)&g.discovery&(g.role=='discovery')&(g.method=='2min')].copy()
 print(len(g),len(ids),'prospective native visits and stars',flush=True)
 with acquire.ThreadPoolExecutor(2)as pool:print(collections.Counter(pool.map(acquire.get_one,g.itertuples(index=False))),flush=True)
def scan():
 a=selection();plans=plan();h,valid=LB.schedule();out=[];summary=[]
 for j,(tic,g) in enumerate(a.groupby('tic',sort=False)):
  mode=g.iloc[0]['mode'];reads='archive' if mode=='cache' else mode
  seq,raw=[search.load(tic,reads,0.0,b)for b in [False,True]]
  if mode=='cache'and set(seq)!=search.info()[1][tic]:continue
  corr=correct(tic,raw);host=search.info()[0][tic]
  prior=[]
  for x in g.itertuples(index=False):
   span=x.last-x.first;d=x.hours/24.
   if min(x.last,x.first)<=0 or span<host.p_in:continue
   if any(abs(x.first-e0)<d*.32 and abs(x.last-e1)<d*.32 and x.sign==sign for e0,e1,sign in prior):continue
   prior.append((x.first,x.last,x.sign))
   r=assess(seq,x);b=assess(corr,x)
   if not r or not b:continue
   summary.append(dict(tic=tic,mode=mode,p=x.p,first=x.first,last=x.last,sign=x.sign,n=r['nvis'],z=r['zc'],drop=r['leave'],zmin=r['zmin'],sap=b['zc'],sdrop=b['leave'],smin=b['zmin'],sapdl=b['dln_fixed'],coverage=r['cover'],wing=r['side']))
   if r['nvis']!=2 or b['nvis']!=2 or r['zc']<6.0 or r['zmin']<3.75 or b['zc']<5.0 or b['zmin']<2.95 or b['dln_fixed']<=0 or r['side']<.22:continue
   minp=max(3.3,host.p_in);maxp=min(168.,host.p_out)
   for n in range(max(1,math.ceil(span/maxp)),math.floor(span/minp)+1):
    p=span/n;dr=x.hours/(24.*host.tau*np.cbrt(p))
    if not .45<dr<1.32:continue
    y=x._replace(p=p,epoch=x.first)
    tests=[u for u in forecast(y,plans.get(tic,[])) if (tic,u[0]) in valid]
    if not tests:continue
    v=assess(seq,y);u=assess(corr,y)
    if not v or not u:continue
    if v['zc']<5.85 or v['zmin']<-.9 or u['dln_fixed']<=0 or v['dln_fixed']<=0:continue
    radius=109.08*host.rad*np.sqrt(v['depthgp']*1.e-6)
    if not .25<radius<2.65:continue
    qq=dict(tic=tic,host=host.name,mode=mode,sign=x.sign,p=p,epoch=x.first,first=x.first,last=x.last,cycles=n,hours=x.hours,depth=y.depth,radius=radius,flux=flux_at(p,host.rad,host.mass,host.teff),tests=tests,ntest=len(tests),early=sum(t[2]!='cutout'for t in tests),sap_z=u['zc'],sap_dl=u['dln_fixed'],sap_leave=u['leave'],sap_depth=u['depthgp'],**v)
    out.append(qq)
  if j%15==0:print(j,'targets',len(summary),'pairs',len(out),'aliases',flush=True)
 ss=pd.DataFrame(summary);ss.to_csv('pair_screen.csv',index=False)
 df=pd.DataFrame(out)
 df.to_csv('pair_aliases.csv',index=False)
 print('pairs',len(ss),'aliases',len(df),flush=True)
 if len(df):print(df.groupby(['tic','host','sign']).agg(n=('p','size'),z=('zc','max'),sap=('sap_z','max'),n_test=('ntest','sum')).round(2))
if __name__=='__main__':
 if sys.argv[1]=='get':get()
 else:scan()
