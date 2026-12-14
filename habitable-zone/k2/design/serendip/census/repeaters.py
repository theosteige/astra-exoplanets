from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
base=Path('tmp/serendip')
x=pd.read_csv('archive/nasa_k2.csv',low_memory=False)
x=x[x.epic_number.astype(str).str.fullmatch('[0-9]{9}')&x.k2_campaign_str.isin(range(1,20))].copy()
x['epic']=x.epic_number.astype(int);x['camp']=x.k2_campaign_str.astype(int)
x=x[x.camp!=9].sort_values(['epic','camp']).drop_duplicates(['epic','camp'])
visits=x.groupby('epic').camp.agg(lambda s:' '.join(map(str,s)))
q=x.groupby('epic').first().drop(columns=['k2_campaign_str','camp'])
q['visits']=visits;q['repeat']=visits.str.contains(' ')
hu=pd.read_csv('archive/hu.tsv',sep='\t',comment='#',dtype=str,low_memory=False)
hu=hu.loc[hu.EPIC.str.strip().str.fullmatch('[0-9]{9}').fillna(False)].copy()
for c in hu.columns:
 hu[c]=hu[c].str.strip()
 if c not in ('SpT','Gaia'):hu[c]=pd.to_numeric(hu[c],errors='coerce')
hu=hu.drop_duplicates('EPIC').set_index('EPIC')
q=q.join(hu)
tic=pd.read_csv('archive/k2ticxmatch_20210831.csv.gz',usecols=['tid','epic','ra','dec','notes'],low_memory=False)
tic=tic[tic.epic.isin(q.index)].drop_duplicates(['epic','tid'])
q=q.join(tic.drop_duplicates('epic').set_index('epic'))
q['ntic']=tic.groupby('epic').tid.nunique()
q['r']=q.Rstar.fillna(q.k2_rad);q['teff']=q.Teff.fillna(q.k2_teff);q['m']=q.Mstar.fillna(q.k2_mass)
q['mag']=q.k2_kepmag.fillna(q.Kpmag)
q=q.dropna(subset=['ra','dec','mag']).reset_index()
print('targets',len(q),'repeats',q.repeat.sum())
print(q[q.repeat].visits.value_counts().head(20))
import gzip
used=set(map(int,gzip.decompress(Path('design/serendip/excluded_epics.txt.gz').read_bytes()).splitlines()))
q['allocated']=q.epic.isin(used)
def sph(ra,de):
 a,b=np.radians(ra),np.radians(de)
 return np.stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],axis=1)
xyz=sph(q.ra.values,q.dec.values)
tree=cKDTree(xyz)
usedtree=cKDTree(xyz[q.allocated])
q['nearest']=usedtree.query(xyz,k=1)[0]*206264.806

u=q[q.repeat&~q.allocated&(q.nearest>=315.)].copy()
u['tmatch']=u.epic.isin(pd.read_csv('design/latek/tic.csv').epic)
u['red']=u.mag-u.k2_kmag
u['plausible']=u.mag.between(8.5,18.5)&((u.red>=2.25)|u.red.isna()|u.teff.between(1500.,4100.)|(u.r<=.61))
print('still available',len(u),'total',u.plausible.sum())
print(u[u.plausible].groupby(['visits','tmatch']).size().unstack(fill_value=0))
print(u[u.plausible &~u.tmatch].assign(col=u.red.fillna(0)).groupby(pd.cut(u.mag,[8.,11.,13.,14.,15.,16.,17.,18.,19.])).col.agg(['count','median']))
u.to_csv(base/'residual.csv.gz',index=False)
