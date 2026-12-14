"""Control and target scheduling using only pre-existing stellar and planetary catalogues."""
from geometry_prior import *
def choose():
 x=pd.read_csv(D/'all_host_metadata.csv.gz',dtype={'st_quarters':str})
 design=pd.read_csv(D/'static_all.csv.gz').nlargest(184,'priority')
 cols=['KIC','cached','n_ps','n_confirm','inband','sched','res','mean_ptransit','geo13','geo16','geo23','near13','near16','near23','rank','nrank','drank','irank','priority']
 m=design[cols].merge(x,on='KIC',validate='1:1',suffixes=('','_old')).copy()
 m['science']=1;m['weight']=m.priority
 assert len(set(m.KIC))==len(m)==184
 prior=assigned();u=prior[~prior.KIC.isin(m.KIC)&~prior.excluded]
 aux=x.set_index('KIC')
 koi=pd.read_csv(R/'koi.csv.gz')
 h=koi[koi.koi_disposition=='CONFIRMED'].copy()
 h=h.rename(columns={'kepid':'KIC'}).merge(u,on='KIC')
 h['mult']=h.KIC.map(aux.multiplicity)
 h['separate']=h.KIC.map(aux.blocked).gt(180.)&h.KIC.map(aux.nearest).gt(125.)
 h=h[h.separate&h.koi_prad.between(.8,3.1)&h.koi_period.between(20.,280.)&h.koi_model_snr.between(10.,60.)]
 def cover(row,role):
  q=np.array(list(map(int,row[role].split())))-1
  counts=np.floor((END[q]-row.koi_time0bk)/row.koi_period)-np.floor((START[q]-row.koi_time0bk)/row.koi_period)
  return int(sum(counts)),int(sum(counts>0))
 h['covered']=h.apply(lambda v:cover(v,'test')[0],axis=1);h['ntested']=h.apply(lambda v:cover(v,'test')[1],axis=1)
 h['seen']=h.apply(lambda v:cover(v,'train')[0],axis=1);h['estimated']=h.koi_model_snr*np.sqrt(h.covered/(h.seen+h.covered))
 h=h[(h.covered>=2)&(h.ntested>=2)&(h.seen>=3)&(h.estimated>5.0)].copy()
 h['weight']=h.koi_period.clip(upper=120.)**.5/(1.+abs(np.log(h.estimated/8.)))*(1.+.18*h.mult.clip(upper=4))*(1.+.26*(h.koi_prad<2.))
 h['science']=0
 c=h.sort_values('weight',ascending=False).drop_duplicates('KIC').head(25)
 print('Control candidates',len(c),c[['KIC','kepler_name','koi_period','koi_prad','mult','covered','ntested','estimated','weight']].round(2).to_string(index=False))
 print('Science pool',len(m),'unique',m.KIC.nunique())
 assert not set(m.KIC)&set(c.KIC)
 m.to_csv(D/'design.csv',index=False);c.to_csv(D/'potential_controls.csv',index=False)
if __name__=='__main__':choose()
