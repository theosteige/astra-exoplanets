"""Static catalog reclassification only. No external time, flux, or image files."""
from pathlib import Path
import sys,io,csv,json,gzip,hashlib
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.special import ndtr,gammainc
D=Path(__file__).resolve().parent;T=D.parent
sys.path.insert(0,str(T))
from census import FIRST,EARLY,hz,xyz,readcat
def read_colors():
 b=gzip.decompress((D/'colors.tsv.gz').read_bytes());assert hashlib.sha256(b).hexdigest()==json.loads((D/'colors.json').read_text())['sha256']
 d=pd.read_csv(io.BytesIO(b),comment='#',sep='\t',dtype=str,keep_default_na=False).iloc[2:].apply(lambda x:x.str.strip()).replace('',np.nan)
 for k in d:
  if k not in ('GaiaDR3','TIC','2MASS','FlagCMD','FlPhotVar'):d[k]=pd.to_numeric(d[k],errors='coerce')
 return d.rename(columns={'_RA':'ra3','_DE':'dec3','RUWE':'ruwe3'})
def kepler_guards(ks):
 protected=[];prior=[];meta={}
 for n in [FIRST,FIRST.parent.parent/'temper/roster.csv.gz',*[Path(z)for z in ['sample.csv','singles/roster.csv','frontier/roster.csv','bonus/roster.csv','side/roster.csv','short/metadata.csv','resolved/metadata.csv','eclipse/guard.csv','gap/metadata.csv','gap/proposal.csv']]]:
  v=pd.read_csv(n,low_memory=False)
  meta[str(n)]=dict(sha256=hashlib.sha256(n.read_bytes()).hexdigest(),n=len(v))
  if n.name=='roster.csv.gz':prior.append(v[['KIC','ra','dec']])
  else:
   protected.append(v[['KIC','ra','dec']])
   if 'donor'in v:protected.append(ks.loc[ks.KIC.isin(v.donor.dropna()),['KIC','ra','dec']])
 protected.append(ks.loc[ks.KIC.isin(EARLY),['KIC','ra','dec']])
 return pd.concat(protected).dropna(),pd.concat(prior).dropna(),meta
def separation(d,v):
 tr=cKDTree(xyz(v.ra,v.dec));distance,i=tr.query(xyz(d.ra,d.dec))
 return 2*np.arcsin(.5*distance)*206264.806,np.asarray(v.KIC)[i]
def compute():
 d=read_colors()
 ks=readcat('ks.csv.gz').rename(columns={'kepid':'KIC'})
 ks['nq']=ks.st_quarters.astype(str).str.count('1')
 a=readcat('input.tsv.gz');b=readcat('tempered.tsv.gz')
 g=ks.merge(a,on='KIC',how='left',validate='1:1').merge(b,on='KIC',how='left',validate='1:1').merge(d,on='KIC',how='left',validate='1:1')
 kept,prior,meta=kepler_guards(ks)
 g['px']=g.plxc.where((g.plxc>0)&(g.e_plxc>0),g.plx);g['pxsn']=(g.plxc/g.e_plxc).where((g.plxc>0)&(g.e_plxc>0),g.plx/g.e_plx)
 g['mg']=g.Gmag-10+5*np.log10(g.px.where(g.px>0))-.75*g.ExtA0.fillna(0.)
 g['mk']=g.Ksmag-10+5*np.log10(g.px.where(g.px>0))-.114*g.ExtA0.fillna(0.)
 g['r_mk']=1.9515-.352*g.mk+.0168*g.mk**2
 g['m_mk']=10.**np.polynomial.polynomial.polyval(g.mk-7.5,[-.642,-.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4])
 g['bp']=g['BP-RP0'].fillna(g['BP-RP']-.43*g.ExtA0.fillna(0.))
 g['isred']=g.bp.gt(1.57)|((g.gmag-g.Ksmag).gt(3.25)&g.bp.isna())
 g['validK']=g.mk.between(4.6,9.8)&(g.pxsn>=5.)&g.isred
 g['mismatch']=np.maximum(g.Rad.fillna(0.)/g.r_mk,g.radius.fillna(0.)/g.r_mk)>1.2
 g['train']=g.validK&g.Teff.between(2600,4400)&(g.ruwe3<1.25)&(g.FlBinUnion==0)&(g.FlagCMD=='Dwarf')&(g.ProbCMD>.75)&g.Ncomp.fillna(0).eq(0)&(g.pxsn>15.)&(g.GOF>.03)&(abs(g.r_mk-g.Rad)<.09)&g.bp.notna()
 model=g[g.train].copy()
 idx=g.validK&g.bp.notna()
 def colors(x):return x[['mk','bp']].values/[.45,.16]
 tree=cKDTree(colors(model));d0,i=tree.query(colors(g[idx]),k=15)
 g.loc[idx,'T_mk']=np.median(model.Teff.values[i],axis=1)
 g.loc[idx,'dist_cmd']=d0[:,-1]
 print('Gaia red crossmatch',len(d),'Kepler index',len(g),'M_K validity',g.validK.sum(),'calibrators',len(model))
 # An independent fallback for very red targets or missing 2MASS photometry.
 idx2=g.mg.between(7.4,15.0)&(g.pxsn>=7)&g.bp.gt(1.57)
 def red(x):return x[['mg','bp']].values/[.5,.17]
 tr=cKDTree(red(model));delta,i=tr.query(red(g[idx2]),k=15)
 for key,col in [('R_g','Rad'),('M_g','Mass'),('T_g','Teff')]:g.loc[idx2,key]=np.median(model[col].values[i],axis=1)
 g.loc[idx2,'d_g']=delta[:,-1]
 g['okG']=idx2&g.d_g.lt(2.5)
 g['okB']=g.Rad.between(.08,.59)&g.Teff.between(2600,4100.)&(g.GOF>.03)
 g['okD']=g.radius.between(.08,.56)&g.teff.between(2600,4050.)
 g['okK']=g.validK&((g.dist_cmd<2.3)|g.bp.isna()|(g.mk>8.2))
 g=g[g.okK|g.okG|g.okB|g.okD].copy()
 g['ruwe']=g.ruwe3.fillna(g.RUWE)
 g['good_ast']=g.ruwe.lt(1.25)&(g.pxsn>=7.)
 g['binary']=g[['FlEBKepler','FlEBGaia','FlGaiaVarBin','FlNSS','FlRVvar']].fillna(0.).sum(axis=1)>0
 g['single']=g.good_ast&~g.binary&g.FlBinUnion.fillna(0).eq(0)&g.Ncomp.fillna(0).eq(0)
 g['T']=g.T_mk.where(g.okK).fillna(g.T_g.where(g.okG)).fillna(g.Teff.where(g.okB)).fillna(g.teff.where(g.okD)).fillna(3600.)
 g['R']=g.r_mk.where(g.okK).fillna(g.R_g.where(g.okG)).fillna(g.Rad.where(g.okB)).fillna(g.radius.where(g.okD))
 g['M']=g.m_mk.where(g.okK).fillna(g.M_g.where(g.okG)).fillna(g.Mass.where(g.okB)).fillna(g.mass.where(g.okD)).fillna(g.R)
 g['model_count']=g[['okK','okG','okB','okD']].sum(axis=1)
 g['prior_id']=g.KIC.isin(prior.KIC)|g.KIC.isin(kept.KIC)
 g['old'],g['peer']=separation(g,prior);g['hard'],g['near']=separation(g,kept)
 g['avoid']=np.minimum(g.old,g.hard)
 g['sep3']=((g.ra3-g.ra)**2*np.cos(np.deg2rad(g.dec))**2+(g.dec3-g.dec)**2)**.5*3600
 g['model_L']=g.R**2*(g['T']/5772.)**4
 g['pmin'],g['rg'],g['mg_limit'],g['pmax']=hz(g['T'],g.model_L,g.M)
 g['P']=g.pmin*1.14
 g['available']=g.dutycycle*g.dataspan
 g['nev']=g.available/g.P
 g['hours']=.78*1.815*g.R*(g.P/g.M)**(1./3.)
 g['noise']=g.rrmscdpp01p5.where(g.hours<=2.1,g.rrmscdpp03p0)
 g['sn16']=.81e6*(.0091577*1.6/g.R)**2/g.noise*np.sqrt(g.nev*(g.hours/np.where(g.hours<=2.1,1.5,3.))**.6)
 g['geo']=.00465047*g.R/(g.M*(g.P/365.256)**2)**(1./3.)
 koi=readcat('koi.csv.gz');g['tce']=g.KIC.isin(readcat('tce.csv.gz').kepid);g['known']=g.KIC.isin(koi[koi.koi_disposition!='FALSE POSITIVE'].kepid);g['koi']=g.KIC.isin(koi.kepid)
 g['small']=g.R.between(.08,.58)&g['T'].between(2600.,4050.)&(g.P>1.)
 g['stratum']=np.select([g.prior_id,g.hard<121,g.old<61,g.old<91,g.old<121],['ID','protected','<61','61–91','91–121'],default='wide')
 return g,meta
def report():
 g,meta=compute()
 g=g[g.small]
 print('possible',len(g),'missing noise',int(g.noise.isna().sum()),'missing duty',int(g.available.isna().sum()))
 for label,x in g.groupby('stratum'):
  print(label,len(x),'single',int(x.single.sum()),'usable',int((x.single&(x.sn16>5)&(x.nev>=4.5)).sum()),'missing noise',int(x.noise.isna().sum()),'N<=2',sum(x.nq<=2))
 x=g[~g.prior_id&(g.hard>=121.)&(g.old>=61.)&~g.binary].copy()
 for name,y in [('standard',x[x.nq>=3]),('two',x[x.nq==2]),('single q',x[x.nq==1])]:
  print(name,len(y),'high sn',sum(y.sn16>=11),'single',sum(y.single),'all quality',sum(y.single&(y.sn16>=6)&(y.nev>=4.5)&(y.model_count>=2)&~y.tce))
  top=y[y.single&~y.tce&(y.nev>=4.5)].nlargest(7,'sn16');print(top[['KIC','nq','T','R','M','kepmag','model_count','avoid','available','pmin','sn16','mismatch']].round(3).to_string(index=False))
 fields='KIC TIC GaiaDR3 2MASS ra dec ra3 dec3 kepmag tm_designation BP-RP mg mk Gmag bp plxc e_plxc px pxsn ruwe FlBinUnion FlagCMD ExtA0 FlPhotVar ruwe3 Ncomp T R M T_mk r_mk m_mk dist_cmd d_g R_g M_g T_g Teff Rad teff radius okK okG okB okD model_count single binary mismatch sep3 pmin pmax rg mg_limit P nev available nq hours noise sn16 geo old peer hard near stratum known koi tce st_quarters'.split()
 x[fields].to_csv(D/'residual.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 (D/'guards.json').write_text(json.dumps(meta,indent=1)+'\n')
if __name__=='__main__':report()
