"""Explore remaining parent catalog counts. No new assignments and no object-level data access."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'ridge'))
from periphery import *
def catalog():
 n=readcat('ks.csv.gz').rename(columns={'kepid':'KIC'})
 n['nq']=n.st_quarters.astype(str).str.count('1')
 nr=n[(n.nq>=3)&(n.rrmscdpp03p0>4)&(n.dutycycle*n.dataspan>110)&(n.kepmag<=18.5)]
 d=models(readg()).rename(columns={'RUWE':'ruwe3','_RA':'r3','_DE':'d3'})
 a=readcat('input.tsv.gz');b=readcat('tempered.tsv.gz')
 zw=nr.merge(a,on='KIC',how='left',validate='1:1').merge(b,on='KIC',how='left',validate='1:1').merge(d,on='KIC',how='left',validate='1:1')
 names=(FIRST,FIRST.parent.parent/'temper/roster.csv.gz','sample.csv','singles/roster.csv','frontier/roster.csv','bonus/roster.csv','side/roster.csv','short/metadata.csv')
 ids=set(EARLY);old=[];timed=[]
 for filename in names:
  z=pd.read_csv(filename);ids.update(z.KIC.dropna().astype(int))
  if 'donor'in z:ids.update(z.donor.dropna().astype(int))
  old.append(z[['ra','dec']])
  if filename in ['sample.csv','singles/roster.csv']:timed.append(z[['ra','dec']])
 old.append(n.loc[n.KIC.isin(ids),['ra','dec']])
 g=zw[~zw.KIC.isin(ids)].copy()
 for name,r in [('avoid',old),('timed',timed)]:
  y=pd.concat(r,ignore_index=True).dropna()
  g[name]=2*np.arcsin(cKDTree(xyz(y.ra,y.dec)).query(xyz(g.ra,g.dec))[0]/2)*206264.806
 g=g[(g.avoid>60)&(g.timed>180)].copy()
 cool=g.FlagCMD.eq('Dwarf')&(g.ProbCMD>.70)&(g.plxc>7*g.e_plxc)&(g.d90<1.75)
 good=(g.RUWE<1.35)&g.Ncomp.fillna(0).eq(0)&(g.GOF>.03)&g.Rad.between(.08,1.05)&g.Teff.between(2600,5900.)
 g=g[good|cool].copy();good=good.loc[g.index];cool=cool.loc[g.index]
 g['R']=g.Rad.where(good,g.R3);g['M']=g.Mass.where(good,g.M3);g['T']=g.Teff.where(good,g.T3)
 g['L']=g.R**2*(g['T']/5772.)**4
 g['P'],g['Run'],g['Out'],g['End']=hz(g['T'],g.L,g.M)
 g=g[g.P.between(1.,260.)&g['T'].between(2600,5700)].copy()
 koi=readcat('koi.csv.gz');confirmed=koi.loc[koi.koi_disposition!='FALSE POSITIVE'].copy();confirmed['one']=1
 g['nknown']=g.KIC.map(confirmed.groupby('kepid').size()).fillna(0).astype(int)
 g['npublished']=g.KIC.map(koi.groupby('kepid').size()).fillna(0)
 g['flags']=g.FlBinUnion.fillna(0).gt(0)|g.RUWE.fillna(1).gt(1.4)
 g['Pout']=g.KIC.map(confirmed.groupby('kepid').koi_period.max())
 g['testp']=g.P*1.16;g['availability']=g.dutycycle*g.dataspan;g['nev']=g.availability/g.testp
 h=.80*1.815*g.R*(g.testp/g.M)**(1./3.)
 g['sn']=.81*1.e6*(.0091577*1.6/g.R)**2/g.rrmscdpp03p0*np.sqrt(g.nev*(h/3.)**.6)
 g['geo']=.00465047*g.R/(g.M*(g.testp/365.25)**2)**(1./3.)
 g['cover']=gammainc(3,g.nev*.67)*gammainc(2,g.nev*.33)
 g['strong']=g['sn']>=11.;g['small']=g.sn*2.25>=11.
 g['priority']=g.geo*g.cover*np.minimum(g.sn/11.,1.)**2
 g['single']=~g['flags']&(g.Ncomp.fillna(0)==0)
 g['clean']=g.ruwe3.fillna(g.RUWE).fillna(9.).lt(1.2)&g[['FlEBGaia','FlEBKepler','FlNSS','FlRVvar','FlGaiaVarBin']].fillna(0.).sum(axis=1).eq(0)
 return g.sort_values('priority',ascending=False)
def exposure(m):
 y=np.zeros((3,2,len(m)))
 for rad,occ in [(1.18,.080),(1.48,.070),(1.87,.05),(2.30,.025)]:
  for f in np.arange(13)/13.+.5/13.:
   P=m.P*(m.End/m.P)**f;geo=.00465047*(m.R+.0091577*rad)/(m.M*(P/365.256)**2)**(1./3.)
   z=m.sn*(rad/1.6)**2*(m.testp/P)**.4
   cov=gammainc(3,.63*m.availability/P)*gammainc(2,.37*m.availability/P)
   for j,q in enumerate([1.35,1.,.8]):
    transfer=ndtr((np.log(z*.79/7./q))/.35)*ndtr((np.log(z*.61/5./q))/.35)
    y[j,int(rad>1.6)]+=occ/13.*geo*cov*transfer
 return y
def main():
 a=catalog();g=a[(a.nev>=4.6)&a.small].copy()
 y=exposure(g);g['risky']=y[0,0]+y[0,1];g['small_y']=y[1,0];g['larger_y']=y[1,1]
 g['detection']=g.small_y+g.larger_y
 print('Diagnostics are static planning only. No assignments, no posterior, no nominal discovery probability.')
 for tag,z in [('wide',g[g.avoid>120]),('90-120',g[g.avoid.between(90,120)]),('60-90',g[g.avoid.between(60,90)])]:
  print(tag,'threshold',len(z))
  for key,m in [('clean_single',z[z.single&z.clean]),('clean_other',z[~z.single&z.clean]),('flagged',z[~z.clean])]:
   print(key,len(m),'cool',sum(m['T']<=3900.),'low_mass',sum(m['R']<=.55),'high_snr',sum(m.strong),'nknown',sum(m.nknown>0),'covq',m.nq.sum(),'weighted',np.round(m[['small_y','larger_y','risky']].sum().values,4))
 z=g[(g.avoid>120)&g.clean].copy()
 cols='KIC ra dec T R M kp P End nq nknown npublished Ncomp ruwe3 RUWE FlBinUnion FlWDS clean single flags avoid timed sn nev geo small_y larger_y detection risky'.replace(' kp ',' kepmag ').split()
 z[cols].sort_values('detection',ascending=False).to_csv('resolved/static_proposal.csv',index=False)
 print(z.nlargest(10,'detection')[['KIC','T','R','P','nq','nknown','Ncomp','ruwe3','RUWE','sn','detection']].round(5).to_string(index=False))
if __name__=='__main__':main()
