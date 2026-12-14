"""Standalone metadata inventory. No individual-event row is authorized or queried here."""
from census import *
import census
Q=Path('proposal')
def candidates():
 Q.mkdir(exist_ok=True)
 h=read('holczer2')
 j=read('kane2')
 for tbl in (h,j):
  for x in tbl.columns:
   if x!='V':tbl[x]=pd.to_numeric(tbl[x],errors='coerce')
 k=readcat('koi.csv.gz').rename(columns={'kepid':'KIC'})
 k=k[k.koi_disposition!='FALSE POSITIVE'].copy()
 k['KOI']=k.kepoi_name.str[1:].astype(float)
 k['num']=k.KOI.astype(int)
 k['npl']=k.KIC.map(k.KIC.value_counts())
 k=k[k.npl.eq(1)].merge(h,on=['KIC','KOI'],validate='1:1').merge(j,how='left',on=['KIC','KOI'],validate='1:1')
 k=k[k.Nt.ge(7)].copy()
 ks=readcat('ks.csv.gz').rename(columns={'kepid':'KIC'})
 b=readcat('output.tsv.gz');a=readcat('input.tsv.gz')
 stars=ks[ks.KIC.isin(k.KIC)].copy().merge(b,how='left',on='KIC',validate='1:1').merge(a[['KIC','RUWE','Ncomp']],how='left',on='KIC',validate='1:1')
 stars['stellar_source']=np.where(stars.Teff.isna(),'DR25 proxy','Berger2020')
 stars['T']=stars.Teff.fillna(stars.teff);stars['M']=stars.Mass.fillna(stars.mass)
 stars['L']=(10**stars.Lum).fillna((stars.teff/5772.)**4*stars.radius**2)
 stars['R']=stars.Rad.fillna(stars.radius)
 stars['P_in'],stars['P_rg'],stars['P_mg'],stars['P_out']=hz(stars['T'],stars.L,stars.M)
 census.P=Q
 guards(stars)
 d=k.merge(stars,on='KIC',validate='1:1')
 d['hz_ratio']=d.P_in/d.koi_period
 s=pd.read_csv('sample.csv')
 d['earlier_ttv']=2*np.arcsin(cKDTree(xyz(s.ra,s.dec)).query(xyz(d.ra,d.dec))[0]/2)*206264.806
 pub=readcat('ps.csv.gz')
 allids=cKDTree(xyz(pub.ra,pub.dec)).query_ball_point(xyz(d.ra,d.dec),30/206264.806)
 d['names']=[' / '.join(pub.pl_name.iloc[ids].tolist())for ids in allids]
 d['n_published']=[len(x)for x in allids]
 return d
def run():
 d=candidates()
 x=d[d.clear&(d.earlier_ttv>180.)&d['T'].between(2600,5750)&(d.R<1.10)&(d.M>0)&(d.hz_ratio<3.35)]
 x=x.sort_values('hz_ratio');x.to_csv(Q/'singles.csv',index=False)
 print('n',len(x))
 for t in [4000,4600,5000,5400,5750]:
  y=x[(x['T']<=t)&(x.Nt>=10)];print(t,len(y),sum((y.Nt>=12)&(y.SNR>=10)),sum(y.hz_ratio<2.15),sum(y.OvRat>=7))
 z=x[(x['T']<4600)|((x.OvRat>=6)&(x.hz_ratio<2.1))|(x.n_published>=2)]
 print(z[['KIC','KOI','names','T','R','M','koi_period','P_in','SNR','Nt','V','OvRat','koi_prad','RUWE']].round(2).head(32).to_string(index=False))
if __name__=='__main__':run()
