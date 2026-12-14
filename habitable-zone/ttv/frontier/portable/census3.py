"""Gaia DR3 reassessment of residual Kepler atlas. No times or flux."""
from color_catalog import *
def models(d):
 a,b=readcat('input.tsv.gz'),readcat('output.tsv.gz')
 g=d.merge(a[['KIC','Ncomp']],on='KIC',validate='1:1').merge(b,on='KIC',validate='1:1')
 g=g[(g.RUWE<1.4)&g.FlBinUnion.eq(0)&g.FlagCMD.eq('Dwarf')&(g.ProbCMD>.7)&(g.plxc>g.e_plxc*10.)&g.Ncomp.fillna(0).eq(0)&g.Teff.between(2600,4650)&g.Rad.between(.07,.82)&(g.GOF>.03)].copy()
 def cols(a):return a[['G0MAG','BP-RP0']].values/[.45,.16]
 tree=cKDTree(cols(g))
 print('Training',len(g),'Tmin',g.Teff.min(),g['G0MAG'].max(),g['BP-RP0'].max())
 dist,i=tree.query(cols(d),k=12);d['d90']=dist[:,-1]
 for key,k in [('Teff','T3'),('Mass','M3'),('Rad','R3')]:
  f=g[key].values[i];d[k]=np.median(f,axis=1)
  d['scatter'+k]=np.std(f,axis=1)
 return d
def assess():
 d=models(readg())
 m=base(d.KIC).merge(d,how='inner',on='KIC',suffixes=('','3'),validate='1:1')
 m['MK3']=m.Ksmag-10.+5.*np.log10(m.plxc.where(m.plxc>0))-.114*m.ExtA0
 m['Rk']=1.9515-.3520*m.MK3+.01680*m.MK3**2
 m['Mk']=10.**np.polynomial.polynomial.polyval(m.MK3-7.5,[-.642,-.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4])
 m.loc[~m.MK3.between(4.6,9.8),['Rk','Mk']]=np.nan
 # If crowding may affect Ks, prioritize DR3 CMD neighbors. Only a design proxy.
 kvalid=m.Ncomp.eq(0)&(abs(m.Rk-m.R3)<.15)
 m['R']=m.Rk.where(kvalid).fillna(m.R3)
 m['M']=m.Mk.where(kvalid).fillna(m.M3);m['T']=m.T3
 m['L']=m.R**2*(m['T']/5772.)**4
 m['rv'],m['rg'],m['mg'],m['em']=hz(m['T'],m.L,m.M)
 m['clean']=m.FlagCMD.eq('Dwarf')&(m.ProbCMD>=.7)&(m.plxc>m.e_plxc*7)&m.FlBinUnion.eq(0)&(m.RUWE3<1.4)
 m['usable']=m.clean&m['T'].between(2600,4250)&(m.R<.73)&(m.d90<1.9)&(m.rv>1.)&(m.rv<130.)
 m['duration']=1.8149*m.R/m.M**(1./3.)*m.rg**(1./3.)
 m['z1']=.87e6*(.0091577/m.R)**2/m.rrmscdpp03p0*np.sqrt(m.dutycycle*m.dataspan/m.rg*(m.duration/3.)**.6)
 m['det16']=m.z1*1.6**2*np.sqrt(.67)
 m['hold16']=m.z1*1.6**2*np.sqrt(.33)
 m['fresh']=~m.fp&(m.nknown==0)&(m.published_sep>60)
 m['core']=m.usable&m.fresh&(m.nq>=8)&(m.det16>8)&(m.hold16>5)
 m['late']=m.core&(m['T']<=3900)&(m.R<=.55)
 m['rescue']=m.usable&m.fresh&(m.nq>=8)&(m.det16*2.44>9.)&(m.hold16*2.44>5)&~m.core
 m['control']=m.usable&~m.fp&(m.nknown>0)&(m.nq>=8)
 m['priority']=np.divide(m.R,(m.M*(m.rg/365.256)**2)**(1./3.))*np.minimum(m.det16/13.,1.)**1.6
 m.to_csv(Z/'gaia.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 for key in ['clean','usable','core','late','rescue','control']:
  r=m[m[key]]
  print(key,len(r),'<=3900',sum(r['T']<=3900),'<=3600',sum(r['T']<=3600),'nquarters',r.nq.sum(),'TESS overlap',r.tess_overlap.sum(),'variable',r.FlPhotVar.eq('VARIABLE').sum(),'crowd',r.Ncomp.gt(0).sum(),'missing',r.Ncomp.isna().sum(),'mad',round(r.d90.median(),2))
 print(m[m.core].sort_values('priority',ascending=False)[['KIC','kepmag','T','Teff','teff','R','Rk','R3','d90','Ncomp','nq','rv','rg','det16','hold16']].round(3).head(12).to_string(index=False))
 print(m[m.control][['KIC','nknown','T','R','nq','Ncomp']].to_string(index=False))
if __name__=='__main__':assess()
