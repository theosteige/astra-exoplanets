from power import BASE,AGE,KEYS
from nearby_catalog import sph
from rank_k2 import stellar
from scipy.spatial import cKDTree
import pandas as pd,numpy as np
from pathlib import Path

def pair(d,x,ra='ra',dec='dec'):
   # Guard against every original science allocation including missed positions.
   h=np.full(len(x),np.inf);i0=x.epic.to_numpy()
   for dt1 in (0.,16.,27.):
    z=d.copy();z['ra']=d[ra]+dt1*d.pmra/(3.6e6*np.cos(np.deg2rad(d[dec])));z['dec']=d[dec]+dt1*d.pmdec/3.6e6
    tree=cKDTree(sph(z,'ra','dec'))
    for dt2 in (0.,16.,27.):
     u=x.copy();u['ra']+=dt2*u.pmra/(3.6e6*np.cos(np.deg2rad(u.dec)));u['dec']+=dt2*u.pmdec/3.6e6
     dist,k=tree.query(sph(u,'ra','dec'),k=2)
     valid=d.epic.to_numpy()[k]!=i0[:,None]
     h=np.minimum(h,np.rad2deg(2.*np.arcsin(np.where(valid,dist,2.).min(axis=1)*.5))*3600.)
   return h
def build():
 dtype={'tid':str,'Gaia':str,'train':str,'tic':str,'source_id':str}
 x=pd.read_csv(BASE/'power.csv',dtype=dtype)
 a=x[x.clean&x.Gaia.notna()&((x.q16>.08)|(x.q25>.25))].copy()
 d=pd.read_csv('design/sample.csv',dtype=dtype)
 s=stellar()
 for orig,k in [('pmRA','pmra'),('pmDEC','pmdec')]:
    d[k]=[float(s.get(e,{}).get(orig)or 0.)for e in d.epic]
 a['nearest_original']=pair(d,a)
 ids={q:pd.read_csv(q,dtype=dtype) for q in ('../ttv/ffi_footprint.csv','../ffi2/roster.csv','design/singlefold/overlaps.csv','design/coherent/checks.csv')}
 for label,reference in list(ids.items())[:2]:
    flag='ffi1'if 'footprint'in label else'ffi2'
    reference['epic']=-1
    for i in ('pmra','pmdec'):
      if i not in reference:reference[i]=0.
      else:reference[i]=reference[i].fillna(0.)
    a[flag+'_distance']=pair(reference.dropna(subset=['ra','dec']),a)
    a[flag+'_match']=a.Gaia.isin(reference.source_id)|(a[flag+'_distance']<315.)
 b=ids['design/singlefold/overlaps.csv']
 c=ids['design/coherent/checks.csv']
 print('coherent context:',c.columns[:7].tolist())
 w=a.merge(b[['epic','k2_excluded','external_overlap','public_index']],how='left',on='epic')
 w['isolated']=w.nearest_original.ge(315.)&w['public_index'].isna()&~w.k2_excluded.fillna(False)&(w.blend<.09)
 d=w[w.isolated].sort_values('q16',ascending=False)
 w.to_csv(BASE/'pilot.csv',index=False)
 d.to_csv(BASE/'directions.csv',index=False)
 print(len(w),len(d),d.test.value_counts().to_dict())
 print(d.groupby('group').agg(n=('epic','size'),q10=('q10','sum'),q16=('q16','sum'),q25=('q25','sum'),t16=('teff16','sum'),s16=('strong16','sum'),r=('r','median'),f1=('ffi1_match','sum'),f2=('ffi2_match','sum'),qweak=('weaker16','sum')).round(3).to_string())
 print(d[['epic','tid','group','train','test','r','prv','q16','external_overlap','ffi1_match']].head(6).round(3).to_string(index=False))
if __name__=='__main__':build()
