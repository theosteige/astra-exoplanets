"""Catalog-only evaluation of stars excluded by the availability and expected-event floor."""
from pathlib import Path
import sys,io,csv,json,gzip,hashlib
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.special import ndtr
D=Path(__file__).resolve().parent;T=D.parent
sys.path.insert(0,str(T))
from census import FIRST,EARLY,hz,xyz,readcat
from opal.inventory import kepler_guards,separation
def records():
 ks=readcat('ks.csv.gz').rename(columns={'kepid':'KIC'})
 ks['nq']=ks.st_quarters.astype(str).str.count('1')
 a=readcat('input.tsv.gz');b=readcat('tempered.tsv.gz')
 g=ks.merge(a,on='KIC',how='inner',validate='1:1').merge(b,on='KIC',how='inner',validate='1:1')
 kept,prior,meta=kepler_guards(ks);monitor=pd.read_csv(T/'opal/metadata.csv')
 blocked=pd.concat([kept,monitor[['KIC','ra','dec']]])
 g['hard'],g['near']=separation(g,blocked);g['old'],g['peer']=separation(g,prior)
 g['identical']=g.KIC.isin(pd.concat([blocked,prior]).KIC)
 g['lum']=10.**g.Lum
 g['prv'],g['prg'],g['pmg'],g['pem']=hz(g.Teff,g.lum,g.Mass)
 for lab,rad in [('dr25',g.radius)]:
  L=rad**2*(g.teff/5772.)**4
  g[lab]=hz(g.teff,L,g.mass)[0]
 g['P']=1.14*g.prv;g['available']=g.dutycycle*g.dataspan
 g['events']=g.available/g.P
 g['hours']=.81*1.815*g.Rad*(g.P/g.Mass)**(1./3.)
 g['noise']=g.rrmscdpp06p0*(6./g.hours).clip(.45,3.)**.27
 g['z1']=.9e6*(.0091577/g.Rad)**2/g.noise
 g['ptransit']=.00465047*g.Rad/(g.Mass*(g.P/365.256)**2)**(1./3.)
 koi=readcat('koi.csv.gz');g['tce']=g.KIC.isin(readcat('tce.csv.gz').kepid)
 live=koi[koi.koi_disposition!='FALSE POSITIVE'].groupby('kepid')
 g['known']=g.KIC.map(live.size()).fillna(0).astype(int)
 g['last']=g.KIC.map(live.koi_period.max()).fillna(0.);g['koi']=g.KIC.isin(koi.kepid)
 return g
def good(g):
 return (~g.identical)&(g.hard>=128)&(g.RUWE<=1.24)&(g.Ncomp.fillna(0.)==0)&(g.plx>10.*g.e_plx)&(g.GOF>.025)&(g.E_Rad/g.Rad<.13)&g.Rad.between(.13,1.19)&(g.nq>=8)&(g.noise>4)&(g.kepmag<16.5)&(g.available>600.)&(g.dutycycle>.58)&(g.P>25.)&(g.hours>2.5)&(g.prv<372)&((g.known>0)|(~g.tce))
def report():
 g=records();m=g[good(g)].copy()
 m['group']=pd.cut(m.old,[0,60,90,125,100000.],labels=['blocked','60-90','90-125','clear'])
 print('input',len(g),'eligible',len(m))
 for label,a in m.groupby('group',observed=True):
  print(label,len(a),'known',sum(a.known>0),'multi',sum(a.known>1))
  for label2,t in [('no known',a[a.known==0]),('known',a[(a.known>0)&(a['last']<.9*a.prv)])]:
   s=t[(t.z1>=1.5)&(t.events>3.2)]
   print(label2,'Z1>1.5 N>3.2',len(s),'Z1>2',sum(s.z1>2.),'N>4',sum(s.events>4.),'T<5000',sum(s.Teff<5000),'prv<200',sum(s.prv<200),'Gtr',round(float(s.ptransit.sum()),4))
   if label=='clear':
    print(s.nlargest(4,'z1')[['KIC','known','Teff','Rad','Mass','kepmag','nq','prv','dr25','events','z1','RUWE']].round(3).to_string(index=False))
 fields='KIC ra dec kepmag Teff Rad Mass lum Dist GOF E_Rad RUWE Ncomp tce koi known last st_quarters nq dutycycle dataspan available prv prg pmg pem dr25 P events hours z1 ptransit hard old group'.split()
 m[fields].to_csv(D/'possible.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':report()
