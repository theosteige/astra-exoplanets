"""Generate exclusion metadata with no flux use. All older target and guard coordinates apply."""
from lookup import *
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
OLD=Path(os.environ['OLD'])
Q=S/'astra-exoplanets/habitable-zone';A=D.parent/'ngts'
def read(p):return json.loads(p.read_text())
def tag(p):
 for prefix,b in [('PROJECT',S),('OLD',OLD),('CACHE',OLD.parent)]:
  if p.resolve().is_relative_to(b):return prefix+'/'+str(p.resolve().relative_to(b))
 raise ValueError(p)
def sky(a,b):
 a,b=np.radians(a),np.radians(b)
 return np.column_stack((np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)))
def use(df):
 df=df.copy()
 for z in ['pmra','pmdec']:
  if z not in df:df[z]=0.
 return df[['ra','dec','pmra','pmdec']].apply(pd.to_numeric,errors='coerce').dropna(subset=['ra','dec']).fillna(0.).to_numpy()
def xyz(d,y):
 a,b,u,v=d.T
 return sky(a+u*y/3.6e6/np.cos(np.radians(b)),b+v*y/3.6e6)
def dist(d,q):
 near=np.full(len(d),np.inf)
 for yr in (-16.,0.,5.,11.):
  h=cKDTree(xyz(q,yr)).query(xyz(d,yr))[0]
  near=np.minimum(near,2.*np.arcsin(h/2.)*206264.80625)
 return near
def identify(n=420):
 p=pd.read_csv(H/'proposal.csv.gz').head(n);p['priority']=p.index+1
 m=pd.read_csv(H/'stars.csv.gz',dtype={'name_2mass':str})
 stars=p.merge(m[[c for c in m.columns if c not in p.columns or c=='source_id']],on='source_id',validate='1:1')
 assert len(stars)==n
 return stars
def active():
 inp={};tic=set();gaia=set();cloud=[]
 def add(path,cat=None):
  df=cat if cat is not None else pd.read_csv(path,dtype=str,keep_default_na=False)
  inp[tag(path)]=dict(rows=len(df),sha256=digest(path))
  for name,target in [('tic',tic),('tid',tic),('TIC',tic),('Gaia',gaia),('gaia',gaia),('source_id',gaia),('gaia_dr3_id',gaia)]:
   if name in df:
    for x in df[name]:
     for part in str(x).split():
      if part.isdigit()and int(part)>0:target.add(int(part))
  ax=next(((a,b)for a,b in [('ra16','dec16'),('ra','dec'),('RA','DEC'),('ra_deg','dec_deg')]if a in df and b in df),None)
  if ax is None:return
  x,y=ax;d=df[[x,y]+[c for c in ['pmra','pmdec']if c in df]].rename(columns={x:'ra',y:'dec'})
  cloud.append(use(d))
 for p in ['survey/stars.csv','survey/hybrid/stars.csv.gz','survey/hybrid_v0/stars.csv.gz','survey/controls.csv','survey/prior_visits.csv','survey/prior_to_gj.csv','outer/late/stars.csv','outer/coralie/stellar.csv','k2/design/optics/analog.csv','k2/findings/isolated/212621588/test_design/analog.csv','k2/design/host_inventory/census.csv.gz','k2/design/superstamp/clusters.csv','ffi2/roster.csv','ffi/EXCLUSIONS.csv','ffi/frontier_proposal.csv']+[f'k2/design/{folder}/sample.csv'for folder in ('precision','coherent','singlefold','tail19','return19','m67')]:
  add(S/p)
 for p in [Q/'temper/roster.csv.gz',Q/'kepler/roster.csv.gz',A/'mirror/all_guard.csv',A/'roster.csv',A/'potential.csv']:add(p)
 add(A/'mirror/verified.json',pd.DataFrame(read(A/'mirror/verified.json')))
 u=S/'outer/spirou/guard.csv';v=pd.read_csv(u,dtype=str);v=v[v.target_name.isin('GJ1103 PM_J09553-2715 Gl299 PM_J18482+0741 GJ3877 GJ4274 Gl699'.split())]
 assert len(v)==7 and set(v.target_name)==set(pd.read_csv(S/'outer/spirou/stars.csv').star);add(u,v);add(S/'outer/spirou/stars.csv')
 a=S/'outer/coralie/grouped.csv';v=pd.read_csv(a,dtype=str);v=v[v.target_name.isin(pd.read_csv(a.parent/'stellar.csv').host)]
 assert len(v)==5;add(a,v)
 for t in ('lc','prep','manifests','tpf','focused','sparse','dv'):
  vals=sorted(set(int(p.name.split('.')[0])for p in (OLD/'data'/t).iterdir()if p.name.split('.')[0].isdigit()))
  tic.update(vals)
  inp['OLD/data/'+t+'/numeric_entries']=dict(rows=len(vals),sha256=sha(('\n'.join(map(str,vals))+'\n').encode()))
 for n in ('main_metrics','metrics2091','metrics575','sparse_all'):
  f=OLD/f'results/{n}.parquet';z=pd.read_parquet(f,columns=['tic']).drop_duplicates()
  tic.update(z.tic.dropna().astype('int64').tolist());inp[tag(f)]=dict(rows=len(z),sha256=digest(f))
 f=OLD/'data/index/coordinates.parquet';known=pd.read_parquet(f,columns=['tic','sector','ra','dec']).dropna()
 inp[tag(f)]=dict(rows=len(known),sha256=digest(f));q=known[known.tic.isin(tic)].drop_duplicates(['tic','ra','dec'])
 cloud.append(use(q))
 controls=set(pd.read_csv(S/'survey/controls.csv').tic);assert controls<=set(q.tic)
 return np.vstack(cloud),tic,gaia,inp,known
def run():
 plan=identify();skyguard,tids,gids,records,m=active()
 assert digest(S/'k2/design/return19/sample.csv')=='9f4069db5f2a1077b38be7d6e8d22097d5a6322a884b8e01138c53d143de4b38'
 assert digest(S/'k2/design/tail19/sample.csv')=='e043daa64210499346ca9e82201a1c514da52663639be8a550e755baa2064e0e'
 print('Additional sky guards',len(skyguard),len(tids),len(gids),flush=True)
 near=dist(use(plan),skyguard);plan['extra']=near
 known=m.drop_duplicates(['tic','ra','dec'])
 kept=plan[(plan.extra>315.)&~plan.source_id.isin(gids)&~plan.tic2.isin(tids)]
 print('Remaining',len(kept),'first 200 disqualified',set(plan.priority.head(200))-set(kept.priority))
 recent=m[m.tic.isin(plan.tic2)].groupby('tic').sector.apply(lambda x:sorted(set(map(int,x)))).to_dict()
 print('Historical 2m',[(r.tic2,r.priority,recent.get(r.tic2),r.extra)for r in kept.itertuples()if r.group=='short'])
 audit=dict(sources=records,n_points=len(skyguard),n_gaia=len(gids),n_tic=len(tids),n_assigned=len(plan),past_short=recent,nearest=near.tolist(),disallowed=sorted(set(plan.priority)-set(kept.priority)))
 write(D/'guard_extra.json',audit)
 return plan,near,tids,gids,m
if __name__=='__main__':run()
