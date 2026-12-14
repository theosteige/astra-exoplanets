"""Metadata-only census for unexamined primary Kepler directions.
No light curves, timing tables or operative discovery plan are created.
Run from ttv/ as python frontier/inventory.py.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from census import *
import census
Z=Path('frontier')
def base(extra=None):
 p=REFS/'ks.csv.gz'
 assert sha(gzip.decompress(p.read_bytes()))==load(str(p)+'.meta')['sha256']
 k=pd.read_csv(p,dtype={'st_quarters':str}).rename(columns={'kepid':'KIC'})
 b=readcat('output.tsv.gz');a=readcat('input.tsv.gz')
 m=k.merge(a,on='KIC',how='left',validate='1:1').merge(b,on='KIC',how='left',validate='1:1')
 m['nq']=m.st_quarters.str.count('1')
 m['snpx']=m.plx/m.e_plx
 m['MK']=m.Ksmag-10.+5.*np.log10(m.plx.where(m.plx>0))
 m['gK']=m.gmag-m.Ksmag
 m['Rmk']=1.9515-.3520*m.MK+.01680*m.MK**2
 m['Mmk']=10.**np.polynomial.polynomial.polyval(m.MK-7.5,[-.642,-.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4])
 m.loc[~m.MK.between(4.6,9.8),['Rmk','Mmk']]=np.nan
 m=m[(m.nq>=5)&(m.rrmscdpp03p0>5)&(m.dataspan>420)&(m.dutycycle>.19)&(m.kepmag<18.7)]
 cool=(m.teff.between(2550,4400)&m.radius.between(.07,.86)) | (m.Teff.between(2550,4400)&m.Rad.between(.07,.86)) | (m.MK.between(4.8,9.8)&(m.snpx>=4.)&(m.gK>2.8))
 if extra is not None:cool|=m.KIC.isin(extra)
 m=m[cool].copy();print('aggregate',len(m),sum(m.Teff<=4200),sum(m.teff<=4200),sum(m.MK>=5.))
 census.P=Z
 guards(m)
 a=pd.concat([pd.read_csv(p,usecols=['KIC','ra','dec'])for p in ['sample.csv','singles/roster.csv']],ignore_index=True)
 m['timing']=2*np.arcsin(cKDTree(xyz(a.ra,a.dec)).query(xyz(m.ra,m.dec))[0]/2)*206264.806
 m['tess_overlap']=m[['tess','tess_only']].min(axis=1)<315
 m=m[m.clear&(m.timing>180.)&~m.KIC.isin(set(a.KIC))].copy()
 koi=readcat('koi.csv.gz').rename(columns={'kepid':'KIC'});pub=readcat('ps.csv.gz')
 groups=koi[koi.koi_disposition!='FALSE POSITIVE'].groupby('KIC').size()
 m['nknown']=m.KIC.map(groups).fillna(0).astype(int)
 m['fp']=m.KIC.isin(koi[koi.koi_disposition=='FALSE POSITIVE'].KIC)
 m['published_sep']=2*np.arcsin(cKDTree(xyz(pub.ra,pub.dec)).query(xyz(m.ra,m.dec))[0]/2)*206264.806
 assert not m.old_kic.any()
 print('disjoint',len(m),'known',sum(m.nknown>0),'FP',sum(m.fp),'only TESS overlap',sum(m.tess_overlap))
 return m
def evaluate(m):
 # An empirical pseudo-Teff scale from independent Berger single-star calibrators.
 # Only a ranking prior, never an updated astrophysical classification.
 b=readcat('output.tsv.gz');a=readcat('input.tsv.gz')
 g=b.merge(a,on='KIC',validate='1:1')
 g=g[(g.RUWE<1.35)&(g.GOF>.04)&(g.Ncomp.fillna(0)==0)&(g.plx>10.*g.e_plx)&(g.Teff<4650)].copy()
 g['MK']=g.Ksmag-10.+5.*np.log10(g.plx);g['gK']=g.gmag-g.Ksmag
 g=g[g.MK.between(4.6,9.8)&g.gK.between(2.5,9)]
 tree=cKDTree(g[['MK','gK']])
 mask=m.MK.between(4.6,9.8)&m.gK.between(2.5,9)
 near,ii=tree.query(m.loc[mask,['MK','gK']],k=12)
 m.loc[mask,'colorT']=np.median(g.Teff.to_numpy()[ii],axis=1)
 m.loc[mask,'colorDist']=near[:,-1]
 m.loc[m.colorDist>.55,'colorT']=np.nan
 m['T']=m.Teff.fillna(m.colorT).fillna(m.teff)
 m['R']=m.Rmk.fillna(m.Rad).fillna(m.radius);m['M']=m.Mmk.fillna(m.Mass).fillna(m.mass)
 m['L']=m.R**2*(m['T']/5772.)**4
 m['rv'],m['rg'],m['mg'],m['em']=hz(m['T'],m.L,m.M)
 m['potential']=m['T'].between(2600,4250)&m.R.between(.08,.70)&m.M.between(.07,.80)&(m.rv>1.)&(m.rv<130.)
 m['astrometry']=np.select([m.MK.between(4.6,9.8)&(m.snpx>8.)&(m.RUWE<1.4)&(m.Ncomp.fillna(0)==0),m.MK.between(4.6,9.8)&(m.snpx>4.)&(m.RUWE<1.7)&(m.Ncomp.fillna(0)==0),m.RUWE>=1.7,m.Ncomp.fillna(0)>0,m.snpx.isna()],['good','fair','high_ruwe','crowded','unknown'],default='weak')
 m['duration']=1.8149*m.R/m.M**(1./3.)*m.rg**(1./3.)
 m['z1']=.87e6*(.0091577/m.R)**2/m.rrmscdpp03p0*np.sqrt(m.dutycycle*m.dataspan/m.rg*(m.duration/3.)**.6)
 m['det16']=m.z1*1.6**2*np.sqrt(.68)
 m['hold16']=m.z1*1.6**2*np.sqrt(.32)
 m['fresh']=~m.fp&(m.nknown==0)&(m.published_sep>60)
 m['good21']=m.potential&m.fresh&(m.nq>=8)&(m.det16>8)&(m.hold16>5)
 m.to_csv(Z/'pilot.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 for key,sub in [('all',m[m.potential]),('favorable',m[m.good21]),('core',m[m.good21&(m['T']<3900)&(m.R<.55)])]:
  print(key,len(sub))
  print(sub.groupby('astrometry').agg(n=('KIC','nunique'),time=('nq','sum'),p50=('rg','median'),z50=('det16','median'),cool=('T',lambda a:(a<3900).sum()),bright=('kepmag',lambda a:(a<16.).sum()),sunfree=('tess_overlap',lambda a:(~a).sum())).round(2))
 s=m[m.good21&m.astrometry.isin(['good','fair'])];print('KIC small',len(s))
 print(s.sort_values('det16',ascending=False)[['KIC','T','teff','R','Rad','radius','MK','gK','snpx','RUWE','nq','kepmag','rv','em','det16','hold16']].round(2).head(10).to_string(index=False))
if __name__=='__main__':evaluate(base())
