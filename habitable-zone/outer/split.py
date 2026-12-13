"""Resolve discovery versus unopened tests strictly from the metadata."""
from common import *
def split():
 h=pd.read_csv('stars.csv').set_index('tic')
 s=pd.read_csv('sectors.csv')
 # Reserve unsearched windows only. Avoid historical investigations if using the prior cache.
 s['discovery']=False;s['role']='test';s['method']=np.where(s.file.notna(),'2min',np.where(s.sector<=104,'qlp','cutout'))
 s.loc[s.was_used,'discovery']=True
 # Freeze historical photometry first. Also reserve the new FFI data in sectors 105+.
 for tic,g in s.groupby('tic'):
  if h.at[tic,'searched'] and h.at[tic,'two']>=3:
   s.loc[g.index[g.file.notna()],'discovery']=True
   continue
  use=g[(g.method!='cutout')&(~g.was_used)]
  n=len(g);been=int(g.was_used.sum());have=n-len(use)-been
  if have>=1 or n<3:
   keep=0
  else:keep=min(len(use),max(1,round(n*.19)))
  # Favour recent sectors and native data for discovery. Hold a mid-baseline sector if possible.
  if keep>0:
   center=np.median(g.sector)
   rank=abs(use.sector-center).to_numpy()+np.where(use.file.isna(),0.,8.)+np.where(use.sector<27,14.,0.)
   ii=np.argsort(rank)
   reserve=use.index[ii[:keep]]
   s.loc[use.index.difference(reserve),'discovery']=True
  else:
   s.loc[use.index,'discovery']=True
 s.loc[s.discovery,'role']='discovery'
 assert not s[s.role=='test'].was_used.any()
 s.to_csv('split.csv',index=False)
 f=s[s.discovery].groupby('tic').size()
 h['discover_n']=f.reindex(h.index).fillna(0).astype(int);h['test_n']=h.n-h.discover_n
 h['n_qlp']=s[s.discovery&(s.method=='qlp')].groupby('tic').size().reindex(h.index).fillna(0).astype(int)
 h['primary']=np.select([h.searched&(h.two>=3)&(h.test_n>0),h.searched&(h.two>=3),h.discover_n>=2,h.discover_n>=1],['cache_test','cache_only','new','limited'],default='none')
 h.to_csv('target_list.csv')
 print(h.groupby(['primary','source'])[['discover_n','test_n','n_qlp']].agg({'discover_n':['size','sum'],'test_n':'sum','n_qlp':'sum'}))
 files=['split.csv','target_list.csv','stars.csv','sectors.csv','catalog.csv','inventory.py','postcoverage.py','split.py','common.py']
 d={k:sha(Path(k).read_bytes()) for k in files}
 d['utc']=now()
 Path('split.sha256.json').write_text(json.dumps(d,indent=2))
if __name__=='__main__':split()
