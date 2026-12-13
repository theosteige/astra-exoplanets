"""Build sign-symmetric inventory and period-harmonic / target catalog flags for prioritization."""
from common import *
import re,csv,io
def stacks():
 ans=[]
 updated={p.stem for p in Path('survey/supplement').glob('*.json')}
 added={p.stem for p in Path('survey/tglc').glob('*.json')}
 for mode in ['archive','cache','supplement','tglc']:
  for f in sorted((Path('survey')/mode).glob('*.json')):
   if mode=='archive' and f.stem in updated:continue
   if mode in ('archive','supplement') and f.stem in added:continue
   v=json.loads(f.read_bytes());b=f.with_suffix('.csv').read_bytes()
   assert sha(b)==v['src']
   if v['nrows']>0:ans.extend(csv.DictReader(io.StringIO(b.decode())))
 d=pd.DataFrame(ans)
 for k in d:
  if k not in ('mode','host','source','hz'):d[k]=pd.to_numeric(d[k])
 return d
def lists(keys):
 def get(x,which):
  t=x[x.tic.isin(keys)].copy()
  t=t[['tic','p','e']].assign(ref=which)
  return t
 a=get(pd.read_csv('catalog.csv'),'inventory')
 b=get(pd.read_csv(R/'known.csv').rename(columns={'pl_orbper':'p','t0':'e'}),'archive')
 c=get(pd.read_csv(R/'external.csv').rename(columns={'pl_orbper':'p','t0':'e'}),'raven_k2')
 d=get(pd.read_csv(R/'submitted_parameters.csv',low_memory=False).rename(columns={'per':'p','epoch':'e'}),'exofop')
 e=get(pd.read_parquet(D/'index/events.parquet',columns=['tic','period','time0bt']).rename(columns={'period':'p','time0bt':'e'}),'tce')
 f=get(pd.read_csv(C/'eumemic_candidates_allsky.csv',low_memory=False).rename(columns={'TIC':'tic','P_d':'p','T0_BJD':'e'}),'eumemic')
 g=get(pd.read_csv(C/'ephemerides_2026-11.csv').rename(columns={'P':'p','T_ref':'e'}),'tschudi')
 h=get(pd.read_csv(C/'inversion_readout_real_new_2026-11.csv').rename(columns={'tic_id':'tic','period_days':'p'}).assign(e=np.nan),'tschudi_screen')
 extra=[(425561347,2.216142,3803.2097,'H'),(82452140,14.67822,np.nan,'H'),(426471754,17.473,np.nan,'H'),(447061717,44.981713,3016.18736,'Skydex')]
 for f1 in sorted(Path('../refs').glob('tess-*.md')):
  for ln in f1.read_text().splitlines():
   m=re.search(r'^\| [^|]+ \| TIC (\d+) \| ([0-9.]+) \| ([0-9.]+) \|',ln)
   if m:extra.append((int(m[1]),float(m[2]),float(m[3]),'Skydex'))
 u=pd.concat([a,b,c,d,e,f,g,h,pd.DataFrame(extra,columns=['tic','p','e','ref'])])
 for k in ['p','e']:u[k]=pd.to_numeric(u[k],errors='coerce')
 u.loc[u.e>2.4e6,'e']-=2457000.
 u=u[u.tic.isin(keys)&(u.p>.1)].drop_duplicates(['tic','p','e'])
 u.to_csv('reference_periods.csv',index=False)
 return u
def rank():
 h=stacks(); keys=set(h.tic); r=lists(keys)
 print('draws',len(h),'targets w/ peaks',len(keys),'periods in reference',len(r),flush=True)
 h['uniform']=h.qsum/h.n
 h['comparable']=(h.n>=3)&(h.n2>=2)&(h.ns2>=2)&(h.uniform>.65)&(h.dr.between(.38,1.45))
 h['best_opp']=[0.]*len(h)
 for chk in [True,False]:
  q=h[h.comparable] if chk else h
  keep=(h.comparable==chk)
  for sign in [-1,1]:
   o=q[q.sign==-sign].groupby('tic').rating.max()
   which=keep&(h.sign==sign)
   h.loc[which,'best_opp']=h.tic[which].map(o).fillna(0.)
 h['margin']=h.rating-h.best_opp
 h['score']=h.rating+.30*h.margin.clip(-4,3)-.65*(h.n<3)-.60*(h.ns2<3)-.43*(h.hz=='edge')-.52*(h.uniform<.81)-.6*(h.dr>1.27)-.30*(h.rp>2.5)
 h=h.sort_values('score',ascending=False)
 a=h[(h.rating>5.55)&(h.rp<3.0)&(h.z>6.25)].copy()
 matches=[]
 priors={k:np.array(list(zip(v.p,v.e,v.ref)),object)for k,v in r.groupby('tic')}
 for x in a.itertuples():
  out=''
  if x.tic in priors:
   p,e,src=priors[x.tic].T;p=p.astype(float);e=e.astype(float)
   rat=x.p/p;mul=np.rint(rat);fac=np.where(rat<1.,np.reciprocal(np.maximum(1.,np.rint(1/rat))),mul)
   ep=np.maximum(abs(phase(x.first,p,e)),abs(phase(x.last,p,e)))
   rel=abs(rat/fac-1.)
   m=(rel<.0025)|(ep<x.hours/24.*.7)|((abs(rat-1)<.006)&(ep<.18))
   if m.any():
    j=np.argmin(np.where(m,rel+(ep<x.hours/24.)*(-.002),np.inf))
    out=f'{src[j]}@{p[j]:.6f}x{fac[j]:.2f} err{rel[j]:.5f} ep{ep[j]:.3f}'
  matches.append(out)
 a['match']=matches
 a.to_csv('ranked.csv',index=False)
 a['eligible']=(a.comparable)&(a.n3>=2)&(a.worst>=-1.)&(a.chi<4.)&(a.uniform>.72)&(a.rp<2.7)&(a.dr.between(.44,1.34))&(a.hz!='edge')&a.match.eq('')
 q=a[a.eligible].drop_duplicates(['tic','sign'])
 q.to_csv('leads.csv',index=False)
 print('q by sign',q.groupby('sign').size().to_dict())
 cols='tic host mode p hours rp flux rating z drop margin n n3 chi uniform dr test'.split()
 print(q[q.sign==1].head(30)[cols].round(3).to_string(index=False))
 print('opposite:');print(q[q.sign==-1].head(8)[cols].round(3).to_string(index=False))
if __name__=='__main__':rank()
