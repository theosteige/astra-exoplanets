"""Feasibility under existing splits. This script opens static rosters, schedule and published catalogs only."""
from static_count import *
import itertools,sys
from scipy.special import ndtr
A=T.parent/'astra-exoplanets'/'habitable-zone'
R=T.parent/'refs'/'kepler'
def assigned():
 prior=[];spent=[];screen=[]
 for tag in ['kepler','temper']:
  root=A/tag
  roster=pd.read_csv(root/'roster.csv.gz',dtype={'st_quarters':str}).assign(survey=tag)
  prior.append(roster)
  for p in root.rglob('prospective.json'):
   spent.extend(int(v['KIC'])for v in json.loads(p.read_text())['targets'])
  spent.extend(int(p.name)for p in (T.parent/(tag+'_reserved')).iterdir()if p.is_dir() and p.name.isdigit())
  for group in root.iterdir():
   if group.is_dir():screen.extend(int(p.name)for p in group.iterdir()if p.is_dir()and p.name.isdigit())
 x=pd.concat(prior,ignore_index=True);spent=sorted(set(spent+screen))
 assert x.KIC.nunique()==len(x)
 x['excluded']=x.KIC.isin(spent)|x.control
 return x
def protected():
 keep=[];check=[4472818,5514383,7517261,7747457,7908367]
 for name in ['sample.csv','singles/roster.csv','frontier/roster.csv','bonus/roster.csv','side/roster.csv','short/metadata.csv','resolved/metadata.csv','eclipse/guard.csv','gap/metadata.csv','gap/proposal.csv','opal/metadata.csv','elongated/metadata.csv','resonance/metadata.csv']:
  v=pd.read_csv(T/name,low_memory=False)
  keep.append(v[['KIC','ra','dec']]);check+=list(v.KIC.dropna().astype(int))
  if 'donor'in v:check+=list(v.donor.dropna().astype(int))
  if 'peer'in v:check+=list(v.peer.dropna().astype(int))
  if 'peers'in v:
   for p in v.peers.dropna():check+=list(map(int,str(p).split()))
 m=pd.read_csv(R/'ks.csv.gz',usecols=['kepid','ra','dec']).rename(columns={'kepid':'KIC'})
 keep.append(m[m.KIC.isin(check)])
 return pd.concat(keep,ignore_index=True).dropna().drop_duplicates('KIC')
def selected():
 all=assigned()
 koi=pd.read_csv(R/'koi.csv.gz').rename(columns={'kepid':'KIC'})
 valid=koi[(koi.koi_disposition!='FALSE POSITIVE')&(koi.koi_period>0.)]
 host=all[(~all.excluded)&all.KIC.isin(valid.KIC)].copy()
 ko=valid.sort_values('koi_period').groupby('KIC')
 rows=ko.tail(1).set_index('KIC')
 host['multiplicity']=host.KIC.map(ko.size())
 for n in ['koi_period','kepler_name','kepoi_name','koi_prad','koi_duration','koi_disposition']:host[n]=host.KIC.map(rows[n])
 host['known_max']=host.KIC.map(ko.koi_prad.max())
 q=xyz(host.ra,host.dec)
 guard=protected()
 dist,ix=cKDTree(xyz(guard.ra,guard.dec)).query(q)
 host['blocked']=dist*206264.8;host['blocker']=guard.KIC.to_numpy()[ix]
 dist,ix=cKDTree(xyz(all.ra,all.dec)).query(q,k=2)
 host['nearest']=dist[:,1]*206264.8;host['peer']=all.KIC.to_numpy()[ix[:,1]]
 host['ratio']=host.prv/host.koi_period
 host['minP']=np.maximum(1.27*host.koi_period,host.prv)
 host['maxP']=np.minimum(host.pem,host.dataspan*.42)
 host['nres']=sum((host.minP<=host.koi_period*rat*1.035)&(host.maxP>=host.koi_period*rat*.965)for rat in (4./3.,1.5,5./3.,2.,2.5,3.))
 host['near_res']=host.nres>0
 host['N']=host.dutycycle*host.dataspan/host.minP
 host['h']=.81*1.815*host.Rad*(host.minP/host.Mass)**(1./3.)
 host['sig']=host.rrmscdpp06p0*(6./host.h).clip(.45,3.)**.27
 host.loc[host.h<4.5,'sig']=host.rrmscdpp03p0
 host.loc[host.h<2.,'sig']=host.rrmscdpp01p5
 host['sn1']=.83e6*(.0091577/host.Rad)**2/host.sig
 host['sn16']=host.sn1*1.6**2*np.sqrt(host.N)
 host['sn24']=host.sn1*2.4**2*np.sqrt(host.N)
 host['testq']=host.test.str.split().str.len()
 host['trainq']=host.train.str.split().str.len()
 host['valid']=(host.blocked>180.)&(host.nearest>125.)&(host.testq>=2)&(host.trainq>=2)&(host.N>3.5)&(host.minP<host.maxP)&(host.known_max<7.)&(host.sn24>7.5)&(host.RUWE<1.27)
 return host
if __name__=='__main__':
 x=selected()
 print('Host rows',len(x),'out of original',len(assigned()),'valid',sum(x.valid),'potential near-res',sum(x.near_res),'multis',sum(x.multiplicity>1))
 for tag,v in x.groupby('survey'):
  print(tag,len(v),'valid',sum(v.valid),'near-res',sum(v.near_res),'valid+near',sum(v.near_res&v.valid),'N',sum((v.N>4)&v.valid),'5+,1.6',sum((v.N>=5)&v.valid&(v.sn16>9.5)))
 fields='KIC kepler_name kepoi_name multiplicity Rad kepmag roi koi_period prv minP maxP ratio N testq sn16 sn24'.replace('roi','Teff').split()
 for key,mask in [('valid',x.valid),('excluded',~x.valid)]:
  u=x[mask&x.near_res].sort_values(['multiplicity','sn16'],ascending=False)
  print(key,len(u));print(u[fields+['blocked','nearest','koi_prad']].head(20).round(2).to_string(index=False))
 names=list(x.columns)
 x.to_csv(D/'all_host_metadata.csv.gz',index=False,compression={'method':'gzip','mtime':0})
