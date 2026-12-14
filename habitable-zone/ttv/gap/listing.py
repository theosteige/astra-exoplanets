"""Static census of possible physically independent Kepler target apertures.
Run from ttv. No light curve product access or role assignment.
"""
from pathlib import Path
import sys,csv,hashlib,io,gzip,math,json
D=Path(__file__).resolve().parent
T=D.parent;ROOT=T.parent
sys.path.insert(0,str(T));sys.path.append(str(T/'resolved'))
from census_meta import catalog,exposure
from periphery import FIRST,EARLY,xyz,cKDTree,readcat,ndtr,pd,np
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rngsep(stars,ref):
 tr=cKDTree(xyz(ref.ra,ref.dec));dist,i=tr.query(xyz(stars.ra,stars.dec))
 return 2.*np.arcsin(.5*dist)*206264.806,np.asarray(ref.KIC)[i]
def search():
 g=catalog();ks=readcat('ks.csv.gz').rename(columns={'kepid':'KIC'})
 ordinary=[];preserve=[];sigs={}
 for n in [FIRST,FIRST.parent.parent/'temper/roster.csv.gz',*[Path(z)for z in ['sample.csv','singles/roster.csv','frontier/roster.csv','bonus/roster.csv','side/roster.csv','short/metadata.csv','resolved/metadata.csv','eclipse/guard.csv']]]:
  w=pd.read_csv(n);sigs[str(n)]=dict(sha256=sha(n),count=len(w))
  if n.name=='roster.csv.gz':
   assert len(w)==(13089 if 'temper'in str(n)else 5824)
   ordinary.append(w[['KIC','ra','dec','kepmag']])
  else:
   preserve.append(w[['KIC','ra','dec']])
   if 'donor'in w:preserve.append(ks.loc[ks.KIC.isin(w.donor.dropna()),['KIC','ra','dec']])
 preserve.append(ks.loc[ks.KIC.isin(EARLY),['KIC','ra','dec']])
 ref=pd.concat(ordinary).reset_index(drop=True);block=pd.concat(preserve).dropna().reset_index(drop=True)
 g['ord'],g['nearest']=rngsep(g,ref);g['hard'],g['forbidden']=rngsep(g,block)
 assert not g.KIC.isin(ref.KIC).any()
 g=g[(g['hard']>121.)&g.ord.between(90.,120.)&g.clean&(g.nev>4.6)&g.small].copy()
 print('selected before filters',len(g),'inner hosts',sum(g.nknown>0),'cool',sum(g['T']<3900.))
 tr=cKDTree(xyz(ref.ra,ref.dec));adjacent=tr.query_ball_point(xyz(g.ra,g.dec),125./206264.806)
 g['peers']=[' '.join(str(int(v))for v in ref.iloc[ix].KIC)for ix in adjacent]
 g['npeers']=[len(v)for v in adjacent];g['mindonor']=[min(ref.iloc[ix].kepmag)for ix in adjacent]
 g['ratio']=g.kepmag-g.mindonor
 for label,v in [('all',g),('cold',g[g['T']<=3900.]),('inner',g[g.nknown>0])]:
  filters=[v.single,v.npeers==1,v.kepmag>=12.,v.mindonor>=12.,abs(v.ratio)<3.,v.ord>91.5,v.nq>=8]
  print(label,'surviving each',[int(f.sum()) for f in filters],'collectively',[int(np.logical_and.reduce(filters[:i]).sum())for i in range(1,8)])
 g[['KIC','ra','dec','T','R','kepmag','peers','mindonor','nq','ratio','single','nknown','sn','nev','ord']].to_csv(D/'audited.csv',index=False)
 # Explicit unsaturated, non-extreme contrast subset with one earlier neighboring target.
 print('peer counts',g.npeers.value_counts().to_dict())
 g=g[g.single&(g.npeers==1)&(g.kepmag>=12.)&(g.mindonor>=12.)&(abs(g.ratio)<3.)&(g.ord>91.)&((g.nq>=8)|((g['T']<4100.)&(g.nq>=3)))].copy()
 print('isolated',len(g),'bright hosts',sum(g.nknown>0),'cool',sum(g['T']<3900.),'rocky',sum(g.strong))
 y=exposure(g);g['risky']=y[0,0]+y[0,1];g['small_y']=y[1,0];g['larger_y']=y[1,1];g['detection']=g.small_y+g.larger_y
 koi=readcat('koi.csv.gz');valid=koi[koi.koi_disposition!='FALSE POSITIVE']
 name={k:'|'.join((o.kepler_name.fillna(o.kepoi_name)).tolist())for k,o in valid.groupby('kepid')}
 g['hosts']=[name.get(k,'')for k in g.KIC]
 n=g.nknown.to_numpy();per=g.Pout.fillna(0.).to_numpy()
 geo=g.geo.to_numpy();inc=np.deg2rad(np.where(n>=2,1.5,3.))
 width=g.R.to_numpy()*.00465047/np.cbrt(g.M.to_numpy()*(np.maximum(1.,per)/365.256)**2)
 predicted=np.mean([ndtr((geo-width*t)/inc)-ndtr((-geo-width*t)/inc)for t in np.linspace(-1.,1.,201)],axis=0)
 g['adjust']=np.where((n>0)&(per<1.1*g.P.to_numpy()),predicted/geo,1.)
 g['score']=(g.small_y+g.larger_y)*g.adjust
 g['rank']=(g.small_y+.6*g.larger_y)*g.adjust
 g=g.sort_values('rank',ascending=False)
 print('estimated',g.score.sum(),g.head(60).score.sum())
 cols='KIC TIC GaiaDR3 2MASS ra dec kepmag tm_designation T R M P End Pout nknown hosts nqu ncomp Ncomp nq ruwe3 RUWE npeers peers ord mindonor ratio hard timed rrmscdpp03p0 rrmscdpp06p0 dutycycle dataspan st_quarters sn nev geo small_y larger_y detection adjust score rank'.split()
 g[[c for c in cols if c in g]].to_csv(D/'eligible.csv',index=False)
 top=g[g['hosts'].ne('')|g['T'].lt(4100.)|g['rank'].gt(.00028)].head(85)
 pd.read_csv(D/'eligible.csv',dtype=str,keep_default_na=False).loc[lambda x:x.KIC.astype(int).isin(top.KIC)].to_csv(D/'proposal.csv',index=False)
 print('provisional',len(top),'hosts',sum(top.nknown>0),'M',sum(top['T']<3900.),'sensitivity',top.score.sum())
 print(top[['KIC','hosts','T','P','sn','npeers','ord','rank']].head(16).round(4).to_string(index=False))
 (D/'count.json').write_text(json.dumps(dict(inputs=sigs,eligible=len(g),provisional=len(top)),indent=1)+'\n')
if __name__=='__main__':search()
