"""Forecast against catalog-only direction coverage and calendar bounds. No new arrays."""
from masto import *
import sys,numpy as np,gzip,csv
OLD=Path(os.environ['OLD'])
sys.path.insert(0,str(D.parent/'ridge'))
import cal
sys.path.insert(0,str(OLD/'.deps'))
from tess_stars2px import tess_stars2px_function_entry
def assess():
 w=read(D.parent/'elongated/forecast/family.json')['8172100'][0]
 assert w['KIC']==8172100 and w['choice']==1
 p,e,d,_=w['prediction']['mean'];pred=np.array(w['prediction']['sample'])
 sky=json.loads(read(D/'tesscut.json')['body'])['results']
 live={int(u['sector']):(int(u['camera']),int(u['ccd']))for u in sky}
 a=tess_stars2px_function_entry(270784880,294.020267,44.056526)
 camera={int(k):(int(cam),int(ccd))for k,cam,ccd in zip(a[3],a[4],a[5])if int(k)>0}
 dates=cal.dates();record=[]
 print('tesscut',live,'propagated nominal',camera,'BTJD = BKJD -2167')
 for k in sorted(set(camera)|set(live)):
  lo,hi=dates[k]
  n=round((2167.+.5*(lo+hi)-e)/p)
  tt=pred[:,1]+n*pred[:,0]-2167.
  cells=np.maximum(lo-tt,tt-hi)
  ll,mid,hh=np.percentile(tt,[2.5,50.,97.5])
  margin=cells-pred[:,2]/2.-2.0
  index=OLD/'data/index'/f'lc{k}.txt.gz'
  if index.exists():
   with gzip.open(index,'rt')as fi:two_minute=any('-0000000270784880-'in i for i in fi)
   ixhash=hashlib.sha256(index.read_bytes()).hexdigest()
  else:two_minute=None;ixhash=None
  record.append(dict(sector=k,start=lo,end=hi,available=k in live,camera=live.get(k,camera.get(k)),geometry_agrees=live.get(k)==camera.get(k),two_minute=two_minute,script_sha=ixhash,cycles=n,clock_lo=ll,clock_med=mid,clock_hi=hh,min_margin=float(margin.min()),samples_touching=int(sum(margin<=0.))))
  print(k,lo,hi,n,round(ll,2),round(mid,2),round(hh,2),round(margin.min(),2),two_minute)
 return dict(KIC=8172100,TIC=270784880,forecast='f838e99779a2062ae8ba6b0e3416852f64c865fea45d26d4edd1350dc544d250',Tmag=13.039,samples=len(pred),tesscut=live,note='Nearest clock to sector midpoint in BTJD, day margin includes 2 days at both ends and half a duration. Camera projection approximate, dates without full cadence knowledge.',epochs=record)
if __name__=='__main__':
 out=assess()
 if len(sys.argv)>1:
  with (D/'calendar.json').open('x')as f:json.dump(out,f,indent=1)
