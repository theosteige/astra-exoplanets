"""TIC-only catalog and prior-art screens. No detector data."""
from protect import *
import math
sys.path.insert(0,str(A))
import screen
def idcheck(st):
 sid=str(st.source_id);path=D/'aliases'/(sid+'.json')
 if not path.exists():return 'missing'
 rec=read(path)
 assert rec['id']==sid and rec['tm']==st.name_2mass and rec['status']==200
 if len(rec['matches'])!=1:return 'ambiguous'
 a=rec['matches'][0]
 if not(a['ID']and a['ID']>0 and a['objType']=='STAR' and a['Tmag']):return 'invalid'
 if st.tic2>0 and st.tic2!=a['ID']:return 'TIC conflict'
 if st.group=='short'and not st.tic2:return 'ambiguous 2min'
 if a['GAIA']!=sid:return 'different Gaia DR2'
 if a['disposition']not in (None,'','SPLIT'):return 'nonstandard disposition'
 def sep(b):
  dec=float(b['dec'])+float(b['pmDEC']or 0.)*16./3.6e6
  ra=float(b['ra'])+float(b['pmRA']or 0.)*16./3.6e6/np.cos(np.radians(dec))
  return np.hypot(((ra-st.ra+180.)%360.-180.)*np.cos(np.radians(st.dec)),dec-st.dec)*3600
 x=sep(a);flux=0.;closest=1.e6;bright=1.e6
 for b in rec['field']:
  if b['ID']==a['ID']or not b['Tmag']:continue
  s=sep(b);closest=min(s,closest);w=10**(.4*(float(a['Tmag'])-float(b['Tmag'])))
  if s<32.:flux+=w
  if s<43. and w>=.4:bright=min(s,bright)
 if x>2.:return 'position'
 if abs(a['Tmag']-st.tmag)>.8:return 'Tmag'
 if st.teff<2600:return 'climate extrapolation'
 if bright<30. or flux>.3:return 'bright neighbor'
 return dict(tic=a['ID'],gaia2=a['GAIA'],tic_sep=x,tic_ra2000=a['ra'],tic_dec2000=a['dec'],tic_tmag=a['Tmag'],tic_teff=a['Teff'],tic_rad=a['rad'],tic_mass=a['mass'],other_32=flux,nearest_tic=closest,receipt_sha=digest(path))
def run():
 plan,near,tids,gids,index=run_protect()
 assert len(list((D/'aliases').glob('*.json')))==len(plan)
 pr=S/'ffi2/metadata/prior_mask.npz';assert digest(pr)==read(pr.with_suffix('.json'))['sha256']
 with np.load(pr)as a:prior=set(a['known'].tolist());fast=set(a['two'].tolist())
 assert fast==set(index.tic.astype('int64'))
 drops={};good=[]
 def drop(i,why):drops[i]=why
 for st in plan.itertuples(index=False):
  k=st.priority;idc=idcheck(st)
  if isinstance(idc,str):drop(k,idc);continue
  tic=idc['tic'];short=st.group=='short'
  if st.source_id in gids or tic in tids:drop(k,'active or previous program');continue
  if (tic in fast)!=short:drop(k,'2min conflict');continue
  if tic in prior:drop(k,'prior identifier mask');continue
  if min(st.extra,st.guard)<(1050 if st.middle else 315):drop(k,'active geometry');continue
  if st.reserves<1.9:drop(k,'single reserve');continue
  if (st.early<2 or st.middle>0):drop(k,'not a TGLC-only prefix');continue
  v=st._asdict();v.update(idc);good.append(v)
 print('Identifier checks',len(good),'of',len(plan),flush=True)
 terms={str(v['source_id']):[str(v['source_id']),str(v['tic']),v['name_2mass']]for v in good}
 prior_info=screen.check(terms);write(D/'prior.json',prior_info)
 vals=[]
 for v in good:
  hits=prior_info['hits'][str(v['source_id'])]
  if hits:
   print('PRIOR',v['priority'],v['tic'],hits[:2],flush=True)
   drop(v['priority'],'exact identifier text');continue
  vals.append(v)
 from collections import Counter
 print('Dropped',Counter(drops.values()),len(vals),'remaining',flush=True)
 write(D/'drops.json',dict(sorted(drops.items())))
 df=pd.DataFrame(vals)
 df.to_csv(D/'clean.csv',index=False,float_format='%.12g')
 print('Selected',len(df),sum(df.group=='short'),sum((df.sn16>=7)&(df.snTest16>=5)))
 print(df.head(4)[['priority','tic','name_2mass','teff','rad','sn16','snTest16']])
from protect import run as run_protect
if __name__=='__main__':run()
