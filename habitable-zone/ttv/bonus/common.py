"""Cross-field discovery check for coherent artifacts.

Measurements come from other released directions only. A clock's own signal
never contributes to the veto mask applied to that clock. No test time series
are read. Detector signs are treated identically.
"""
from detect import *
from scipy.ndimage import maximum_filter1d
import detect,resilient,filtering,injections,itertools
from discovery import loaded
SPAN=167000 # bins of LC/2 from BKJD = 0
def build(folder):
 folder.mkdir(exist_ok=True);r,f=allocation()
 keys=list(r);peak=np.zeros((len(r),SPAN),dtype='f4')
 for j,k in enumerate(keys):
  data=prepare(k)
  for hours in [1.68,2.42,3.48,5.]:
   i,z,w=maps(data,hours/24.)
   assert i>=0 and i+len(z)<=SPAN
   zoom=maximum_filter1d(np.abs(z),size=7,mode='nearest')
   win=slice(i,i+len(z))
   peak[j,win]=np.maximum(peak[j,win],np.where(w>0,np.maximum(zoom,.001),0))
  if j%8==0:print('Maps',j,k,flush=True)
 active=peak>0;moderate=peak>4.3;strong=peak>7.0
 count=lambda m:m.sum(axis=0,dtype=np.int16)-m
 n=count(active);a=count(moderate);b=count(strong)
 # Veto only when at least three comparison directions have overlapping coverage.
 veto=(n>=3)&((b>=2)|((a>=3)&(a>=.16*n)))
 veto=maximum_filter1d(veto,size=15,axis=1,mode='constant')
 result={}
 for j,k in enumerate(keys):
  mask=veto[j];start=np.flatnonzero(mask&~np.r_[False,mask[:-1]])
  end=np.flatnonzero(mask&~np.r_[mask[1:],False])+1
  assert len(start)==len(end) and int(sum(end-start))==int(mask.sum())
  # No cadence values of other fields are needed by this target downstream.
  result[str(k)]=dict(intervals=np.column_stack([start,end]).tolist(),total=int(active[j].sum()),vetoed=int((mask&active[j]).sum()),monitored=int(((n[j]>=3)&active[j]).sum()))
 path=folder/'intervals.json';blob=(json.dumps(dict(allocation=H,detector='standard',veto=result),indent=1)+'\n').encode()
 if path.exists():assert path.read_bytes()==blob
 else:atomic(path,blob)
 print('Masks',sum(z['vetoed']for z in result.values()),sum(z['total']for z in result.values()),sha(blob),flush=True)
def flags(folder):
 v=load(folder/'intervals.json')
 assert v['allocation']==H
 ans={}
 for s,obj in v['veto'].items():
  q=np.zeros(SPAN,dtype=bool)
  for i,j in obj['intervals']:q[i:j]=1
  ans[int(s)]=q
 return ans
def blocked(k,t,mask):
 j=np.rint(t/STEP).astype(int);assert np.min(j)>=0 and np.max(j)<SPAN
 return mask[k][j]
def activate(folder):
 mask=flags(folder)
 def clean(k,disk=None):
  for z,t,s,p in loaded(k,disk):
   if not len(t):continue
   ok=~blocked(k,t,mask)
   yield z,t[ok],s[ok],p[ok]
 filtering.loaded=clean
 resilient.start()
def companion():
 # Mask the previously reported 40.29 d signal at its discovery-only fit.
 # This remains exploratory and cannot turn the known signal into a new one.
 row=allocation()[0][6146676];v=load(BASE/'primary/6146676.json')['dip'][0]
 s=detect.detect(row,extra=[(v['P'],v['E'],v['d']*1.1)])
 return s
def run_common(folder):
 if not (folder/'intervals.json').exists():build(folder)
 activate(folder)
 for start,end in [(7,34),(1,6)]:
  args=argparse.Namespace(start=start,end=end,disk=None,out=folder/'profiles',rich=False)
  detect.run(args)
 injections.run(folder/'injected')
 x=companion();name=folder/'secondary6146676.json'
 if not name.exists():atomic(name,(json.dumps(x,indent=1)+'\n').encode())
 print('Independent search after masking',[(round(v[0]['rank'],2),round(v[0]['P'],6))for v in [x['dip'],x['bright']]],flush=True)
if __name__=='__main__':
 folder=BASE/'cross'
 if '--masks'in sys.argv:build(folder)
 else:run_common(folder)
