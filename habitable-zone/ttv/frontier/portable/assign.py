"""Allocate untouched Kepler quarter roles from public metadata only."""
from neighbors import *
import itertools
SALT='KIC-GAIA-December-2026-A'
def groups(a,dist=120.):
 coords=xyz(a.ra,a.dec)
 groups={k:{k}for k in a.KIC}
 for i,j in sorted(cKDTree(coords).query_pairs(2*np.sin(np.radians(dist/3600.)/2))):
  k,l=map(int,[a.KIC.iloc[i],a.KIC.iloc[j]])
  s=groups[k]|groups[l]
  for v in s:groups[v]=s
 return sorted(set(tuple(sorted(v))for v in groups.values()))
def choose(gr,qs):
 allq=set.union(*[set(qs[k])for k in gr]);pool=sorted(allq-set.union(*[{min(qs[k]),max(qs[k])}for k in gr]))
 n=len(allq);nr=max(2,round(.305*n))
 def score(t):
  s=0
  for k in gr:
   sizes=qs[k];solid=set(sizes);v=set(t)&solid;d=solid-v
   if len(v)<2 or len(d)<5:return float('-inf')
   ratio=sum(sizes[j]for j in v)/sum(sizes.values())
   # Hold about one third of available integration, spanning detector seasons and years.
   spread=(max(v)-min(v))/(max(solid)-min(solid))
   s-=10.*abs(ratio-.320)+.6*abs(len(v)-round(.305*len(solid)))+.45*sum(1 for j in v if j+1 in v)
   s+=.52*len({j%4 for j in v})+.17*len({j%4 for j in d})+.22*spread
  u=int(sha((SALT+repr((gr,t))).encode())[:10],16)/16**10
  return s+.35*u
 best=max(itertools.combinations(pool,nr),key=score);assert np.isfinite(score(best))
 return set(best)
def plan():
 a=pd.read_csv(Z/'neighbors.csv.gz',dtype={'GaiaDR3':str,'TIC':str,'dr4':str,'st_quarters':str}).copy()
 f=pd.read_csv(Z/'keys.csv.gz')
 assert a.KIC.is_unique and set(f.KIC)==set(a.KIC)and len(f)==3456 and len(a)==220
 assert set(a.KIC[a.cal])==set(CONTROLS)and sum(a.core)==213 and sum(a.late)==92
 assert a.kepler.min()>60 and a.other.min()>315 and a.timing.min()>180 and a.clear.all()and not a.old_kic.any()
 assert a.score4.max()<1. and a.dr4.is_unique and a.GaiaDR3.is_unique
 # HZ ranking proxies. The two-color fits are for selection only.
 a['category']=np.select([a.cal,a.late],['control','cool'],default='extension')
 a['quality']=a.priority/(1.+a.fraction8)**1.5
 a.loc[(a.ruwe4>1.4)|(a.multi4>4),'quality']*=.35
 a.loc[(a.unknown8>0)|a.ruwe4.isna(),'quality']*=.8
 a['key']=np.select([a.cal,a.late],[0,1],default=2)
 a=a.sort_values(['key','quality','KIC'],ascending=[True,False,True]).reset_index(drop=True)
 a['index']=np.arange(1,len(a)+1)
 qs={k:dict(zip(p.quarter,p.expected))for k,p in f.groupby('KIC')}
 y={};meta={}
 for gr in groups(a):
  hold=choose(gr,qs)
  for k in gr:
   x=a.loc[a.KIC==k].iloc[0];q=set(qs[k])
   expected={j+1 for j,c in enumerate(x.st_quarters)if c=='1'}
   assert q<=expected
   def enc(s):return ' '.join(map(str,sorted(s)))
   rec=dict(group=min(gr),missing=enc(expected-q),train=enc(q-hold),test=enc(q&hold))
   for key,j in [('test',hold),('train',q-hold)]:
    rec[key+'_bytes']=sum(qs[k][i]for i in q&j)
    for i in q&j:y[k,i]=key
   meta[k]=rec
 a=pd.concat([a,pd.DataFrame([meta[k]for k in a.KIC])],axis=1)
 a['test_fraction']=a.test_bytes/(a.train_bytes+a.test_bytes)
 assert a.test_fraction.between(.21,.44).all()
 a['pmin']=np.maximum(.75*a.rv,4.)
 a['pmax']=np.minimum(410.,1.18*a.em)
 a.loc[a.cal,'pmin']=4.;a.loc[a.cal,'pmax']=220.
 assert a.pmin.lt(a.pmax).all()
 # Preserve exact string forms of long identifiers. Stated precision suffices for screening.
 keep='index KIC TIC GaiaDR3 dr4 2MASS ra dec _RA3 _DE3 Gmag kepmag category group'.split()
 keep+='T R M L d90 T3 R3 M3 Teff4 ruwe4 multi4 class4 RUWE3 Teff Rad Mass GOF MK3 Rk Mk nearest4 fraction4 fraction8 fraction12 unknown8 neighbors20 rare Ncomp G0MAG BP-RP0 e_G0MAG e_BP-RP0 ProbCMD FlagCMD FlBinUnion rv rg mg em pmin pmax duration rrmscdpp03p0 dutycycle dataspan det16 hold16 quality kepler timing other tess tess_only tess_overlap published_sep st_quarters missing train test train_bytes test_bytes test_fraction'.split()
 a[keep].to_csv(Z/'roster.csv',index=False,float_format='%.13g')
 f['role']=[y[k,q]for k,q in zip(f.KIC,f.quarter)]
 f=f.sort_values(['KIC','quarter'])
 f.to_csv(Z/'roles.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 koi=readcat('koi.csv.gz')
 p=koi[koi.kepid.isin(CONTROLS)].copy();p['recover']=p.apply(lambda r:r.kepler_name==CONTROLS[r.kepid],axis=1)
 assert sum(p.recover)==len(CONTROLS)and (p.loc[p.recover,'koi_disposition']=='CONFIRMED').all()
 p.to_csv(Z/'published.csv',index=False)
 agg=a.groupby('category').agg(n=('KIC','count'),n_test=('test_bytes','sum'),n_train=('train_bytes','sum'),frac_min=('test_fraction','min'),frac_max=('test_fraction','max'),tess=('tess_overlap','sum'),safeneighbor=('fraction4',lambda x:(x<.05).sum()))
 print(agg.round(4).to_string());print(f.groupby('role').agg(n=('KIC','count'),size=('expected','sum')))
 print('Overlaps',a.loc[a.group.duplicated(False),['KIC','group','train','test']].to_string(index=False))
 print('no key',a[a.missing!=''][['KIC','missing']].to_string(index=False));print('case',a[a.cal][['KIC','group','train','test']].to_string(index=False))
 print('First stars',a[~a.cal].head(8)[['KIC','T','R','Teff4','fraction4','fraction8','det16','hold16','pmin','pmax']].round(3).to_string(index=False))
if __name__=='__main__':plan()
