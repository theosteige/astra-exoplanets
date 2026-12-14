from geography import *
path=Path('../k2/design/latek/potential.csv')
cohort=pd.read_csv('roster.csv')
df=pd.read_csv(path,dtype={'Gaia':'string'})
assert len(cohort)>0 and len(df)==3367
tree=cKDTree(xyz(df.ra.to_numpy(),df.dec.to_numpy()))
sep=np.minimum.reduce([2*np.arcsin(tree.query(moved(cohort,y))[0]/2)*206264.8 for y in (0,5,11)])
print('K2',len(df),'FFI2',len(cohort),'min arcsec',sep.min(),'min TARS arcsec',sep[cohort.tars_ok].min(),'K2 digest',sha(path),'roster',sha('roster.csv'))
assert set(cohort.source_id).isdisjoint({int(x) for x in df.Gaia.dropna()if x.isdigit()})
assert np.all(sep>np.where(cohort.tars_ok,1050.,315.))
