"""Local public archive crosscheck for the statically eligible stars only."""
from identity import *
from collections import defaultdict
import hashlib
def make():
 roster=[v for v in read(D/'eligible.csv')if v['ranked']=='1']
 keys={v['KIC']:v for v in roster};terms={};hits={};filtered={}
 tce=read(K/'tce.csv.gz');kois=read(K/'koi.csv.gz');ps=read(K/'ps.csv.gz')
 others={v['KIC']for v in read(D.parent/'innerguard/screen.csv')}
 assert not others.intersection(keys)
 for k,v in keys.items():
  tid=v['TIC'];gaia=v['GaiaDR3'];tm=v['tm'].lstrip('J')
  terms[k]=[k,'KIC '+k,'KIC'+k,'TIC '+tid,'TIC'+tid,gaia,'J'+tm,tm]
  hits[k]=dict(TCE=[z for z in tce if z['kepid']==k],KOI=[z for z in kois if z['kepid']==k],
               PS=[z for z in ps if z['tic_id']=='TIC '+tid or z['gaia_dr3_id'].split()[-1:]==[gaia]])
  if any(hits[k].values()):print('conflict',k,hits[k])
 with (D/'tce.csv').open('x')as f:
  q=csv.DictWriter(f,list(tce[0]));q.writeheader()
  for a in hits.values():q.writerows(a['TCE'])
 save(D/'local.json',dict(terms=terms,hits=hits,source={'NEA/'+j:digest((K/j).read_bytes())for j in ('tce.csv.gz','koi.csv.gz','ps.csv.gz')}))
 print('targets',len(keys),'conflicts',sum(any(v.values())for v in hits.values()))
if __name__=='__main__':make()

