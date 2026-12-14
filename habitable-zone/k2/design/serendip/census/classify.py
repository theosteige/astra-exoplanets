import numpy as np,pandas as pd
from pathlib import Path
D=Path('tmp/serendip')
s=pd.read_csv(D/'residual.csv.gz')
s=s[s.plausible].copy()
t=pd.concat([pd.read_csv(D/'epic_tic.csv',dtype={'GAIA':str}),pd.read_csv('design/latek/tic.csv',dtype={'GAIA':str})]).drop_duplicates('ID')
a=s[['epic','tid','teff','r','mag','visits','nearest','tmatch','tm_name','ntic','ra','dec','red']].merge(t,left_on='tid',right_on='ID',suffixes=['_ep',''])
a['epic']=a.epic_ep.astype(int)
a['mk']=a.Kmag+5*np.log10(a.plx)-10
a['rm']=1.9515-.3520*a.mk+.01680*a.mk**2
a['tc']=a.Teff.fillna(3300)
a['color']=a.gaiabp-a.gaiarp
a['good']=a.mk.between(4.5,10.8)&a.rm.between(.08,.7)&(a.plx/a.e_plx>5.)&a.duplicate_id.isna()&a.disposition.isna()
a['primary']=(a.rm<=.56)&(a.tc<4100.)&a.good
a['idproof']=a.tm_name.str.endswith('?')
a.loc[:,'idproof']=[str(i).endswith(str(j)) for i,j in zip(a.tm_name,a.TWOMASS)]
a['slope']=a.pmRA**2+a.pmDEC**2
a['lum_est']=a.rm**2*(a.tc/5772.)**4
a['p_rv']=365.25*(a.lum_est/1.49)**.75/np.sqrt(a.rm*.98)
a['depth16']=1.e6*(1.6/(109.076*a.rm))**2/(1.+a.contratio.fillna(.2))
a['snr16']=a.depth16/np.hypot(90,140*10**(.24*(a.mag-12)))*np.sqrt(1.815*a.rm*(a.p_rv/(.98*a.rm))**(1/3)/.49*.65)
print('Candidates',len(a),a.good.sum(),a.primary.sum(),sum(a.good&a.idproof&(a.contratio.fillna(0)<.30)))
print(a[a.good].groupby('visits').agg({'primary':'sum','good':'count','snr16':'max'}).round(2))
f=a[a.good].sort_values('snr16',ascending=False)
print(f[['epic','tid','visits','mag','Tmag','plx','Kmag','rm','tc','color','contratio','p_rv','snr16','idproof','tmatch']].round(3).head(15).to_string(index=False))
a.to_csv(D/'classified.csv.gz',index=False)
