"""Campaign-specific comparison-star residuals for recognizing shared K2 artifacts.
Only discovery time series appear in these inputs. Targets from different campaigns
are not mixed. Timestamp comparison uses a common BKJD cadence lattice.
"""
from search import *
from collections import defaultdict
MAP=Path('tmp/ensemble')
def choose(campaign,n=650):
 lock=D/'ensemble.json'
 if lock.is_file()and n==650:
  m=json.loads(lock.read_bytes()).get(str(campaign))
  if m:return [sample()[e]for e in m['epics']]
 # Calibration with bright and faint stars. Skip all known controls.
 rows=[r for r in sample().values() if not r.control and campaign in r.train and paths(r.epic,campaign)[1].exists()]
 rows.sort(key=lambda r:sha(str(r.epic).encode()))
 return rows[:n]
def contrast(y,ix):
 a=np.full(4500,np.nan)
 a[ix]=y
 core=a[3:-3];wing=np.nansum([a[:-6],a[1:-5],a[5:-1],a[6:]],axis=0)
 count=np.sum([np.isfinite(k)for k in [a[:-6],a[1:-5],a[5:-1],a[6:]]],axis=0)
 d=wing/np.maximum(count,1)-core
 m=(count>=3)&(np.isfinite(core))
 if m.sum()<500:return None
 d=d[m];d-=np.median(d)
 v=np.full(len(a),np.nan);v[np.where(m)[0]+3]=d/max(mad(d),10.)
 return v
def build(campaign,n=650):
 rows=choose(campaign,n)
 if len(rows)<30:return
 # Set the index origin from a typical exposure time, near the center of the campaign.
 data=[]
 for target in rows:
  b,m=retrieve(target.epic,campaign)
  a=series(b)
  if a is None:continue
  t,y=a
  data.append((target.epic,t,y,m['sha256']))
 if not data:return
 return build_map(campaign,data,MAP,len(rows))
def build_map(campaign,data,folder,total,anchor=None):
 if anchor is None:anchor=np.median([np.median(t)for _,t,_,_ in data]);ref=next(t for _,t,_,_ in data if len(t)>1000);anchor=ref[abs(ref-anchor).argmin()]
 T=[];Z=[];sources=[]
 for e,t,y,digest in data:
  j=np.rint((t-anchor)/CAD).astype(int)+2250
  if min(j)<0 or max(j)>=4500 or np.any(np.diff(j)<=0):continue
  a=contrast(y,j)
  if a is None:continue
  tt=np.full(4500,np.nan);tt[j]=t;T.append(tt);Z.append(a);sources.append([e,digest])
 if len(T)<15:return
 T=np.asarray(T);Z=np.asarray(Z);cnt=np.sum(np.isfinite(Z),axis=0)
 ok=cnt>max(10,.2*len(T));cnt=cnt[ok];T=np.nanmedian(T[:,ok],axis=0);Z=Z[:,ok]
 offset=np.nanmedian(Z,axis=0);scale=1.4826*np.nanmedian(abs(Z-offset[None,:]),axis=0)
 a=np.column_stack([T,cnt,offset,scale,(Z>3.).sum(axis=0)/cnt,(Z<-3.).sum(axis=0)/cnt,(Z>5.).sum(axis=0)/cnt,(Z<-5.).sum(axis=0)/cnt])
 folder.mkdir(parents=True,exist_ok=True)
 np.savetxt(folder/f'c{campaign}.csv',a,delimiter=',',header='bkjd,n,median,robust_sd,dip3,rise3,dip5,rise5',fmt='%.8f',comments='')
 (folder/f'c{campaign}_sources.json').write_text(json.dumps(sources))
 print(campaign,total,len(sources),len(T),np.round(np.quantile(abs(a[:,2:]),[.5,.90,.95,.99,.999],axis=0),3),flush=True)
 print('extremes',campaign,a[np.argsort(-(a[:,6]+a[:,7]))[:8]].round(4),flush=True)
@lru_cache()
def table(campaign):
 p=MAP/f'c{campaign}.csv'
 if not p.exists():return None
 meta=D/'ensemble.json'
 if meta.exists()and MAP==Path('tmp/ensemble'):
  known=json.loads(meta.read_text()).get(str(campaign))
  if known and sha(p.read_bytes())!=known['table_sha256']:
   raise RuntimeError('campaign comparison changed')
 return np.loadtxt(p,skiprows=1,delimiter=',')
def near(c,t,width):
 a=table(c)
 if a is None:return None
 b=a[abs(a[:,0]-t)<max(.75*CAD,.5*(CAD+width))]
 if not len(b):return None
 return np.max([abs(b[:,2]),b[:,3],b[:,4],b[:,5],b[:,6],b[:,7]],axis=1)
if __name__=='__main__':
 for c in map(int,sys.argv[1:]):build(c)
