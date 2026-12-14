"""Count single-campaign M dwarf opportunities without opening any flux data."""
from catalogue import *
import pandas as pd,numpy as np
def estimates():
 obtain();get_hu();xmatch()
 x=pd.read_csv(ARCH/'nasa_k2.csv',low_memory=False)
 a=x[x.epic_number.astype(str).str.fullmatch('[0-9]{9}')&x.k2_campaign_str.isin([1,2,3,4,5,6,7,8,10,11,12,13,14,15,16,17,18])].copy()
 a['epic']=a.epic_number.astype(int);a['camp']=a.k2_campaign_str.astype(int)
 a=a.drop_duplicates(['epic','camp']);a=a[~a.epic.duplicated(keep=False)].copy()
 hu=pd.read_csv(ARCH/'hu.tsv',sep='\t',comment='#',dtype=str,low_memory=False)
 hu=hu[hu.EPIC.str.strip().str.fullmatch('[0-9]{9}').fillna(False)].copy()
 hu=hu.assign(epic=hu.EPIC.astype(int),R=pd.to_numeric(hu.Rstar,errors='coerce'),M=pd.to_numeric(hu.Mstar,errors='coerce'),T=pd.to_numeric(hu.Teff,errors='coerce'),D=pd.to_numeric(hu.Dist,errors='coerce'))
 hu=hu.drop_duplicates('epic').set_index('epic')
 a=a.join(hu[['R','M','T','D']],on='epic')
 tic=pd.read_csv(ARCH/'k2ticxmatch_20210831.csv.gz',usecols=['tid','epic','ra','dec','notes'],low_memory=False)
 tic=tic.drop_duplicates('epic').set_index('epic');a=a.join(tic,on='epic');a=a[a.tid.notna()].copy();a.tid=a.tid.astype(int)
 a['r']=a.R.fillna(a.k2_rad);a['mass']=a.M.fillna(a.k2_mass);a['t']=a['T'].fillna(a.k2_teff)
 a['mag']=a.k2_kepmag
 a['SNR']=1e6/(a.r*109.076)**2/np.hypot(100.,120*10**(.24*(a.mag-12)))*2.8
 a=a[(a.r.between(.09,.55))&(a.mass.between(.075,.7))&a.t.between(2500,4070)&a['mag'].between(8.,18.)&((a.mag-a.k2_kmag)>2.4)].copy()
 k,_=catalog();history=pd.read_csv(k,usecols=['epic_hostname','pl_orbper','disposition'])
 history['epic']=pd.to_numeric(history.epic_hostname.str.extract(r'(\d{9})')[0],errors='coerce')
 a['known']=a.epic.isin(history.epic)
 print('all single',len(a),'HU',a.R.count(),'host',sum(a.known))
 # Public sector counts only. The frozen rows also preserve exclusions for
 # other active TESS searches and the ordering used before selecting the sample.
 geom=pd.read_csv('design/tess_metadata.csv')
 a=geom.merge(a,on=['epic','tid'],how='left',validate='one_to_one',sort=False)
 if a.r.isna().any():raise RuntimeError('input catalog drift')
 Path('tmp').mkdir(exist_ok=True)
 a.to_csv('tmp/unique.csv',index=False)
 print('external metadata rows',len(a),'TESS coverage',sum(a.TESS>0))
if __name__=='__main__':estimates()
