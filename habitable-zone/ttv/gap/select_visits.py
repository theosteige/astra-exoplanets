"""Project restricted dates onto each science field. Never swap prior training and test assignments."""
from freeze_headers import *
from itertools import groupby
import math
def choose():
 meta=keyed(D/'metadata.csv');screen=keyed(D/'screen.csv')
 g={(r['KIC'],r['quarter']):r for r in rows(D/'peer_roles.csv')}
 orient=rows(D/'orientations.csv');d=keyed(D/'detector.csv')
 projected={(r['KIC'],r['q']):r for r in rows(D/'projected.csv')}
 result=[];out=[]
 for k,group in groupby(orient,key=lambda r:r['KIC']):
  item=[];u=screen[k]
  for r in group:
   q=r['q'];p=g[k,q];s=projected[k,q];why=[]
   if int(p['promoted']):why.append('earlier_test')
   if d[k]['ok']!='1'or int(r['same_channel'])!=1:why.append('uncertain')
   if abs(float(s['center_dx']))>2.5 or abs(float(s['center_dy']))>2.5:why.append('inconsistent_WCS')
   if int(r['cross_padded'])or int(r['col'])or int(s['peer_col']):why.append('electronic')
   if float(r['dx_gap'])<=10.:why.append('column_margin')
   if int(s['bright_aligned']):why.append('bright')
   if int(s['bright_core']):why.append('bleed')
   if float(r['d_edge']or 0)<8.:why.append('distance')
   if meta[k]['flags']or meta[p['peer']]['flags']:why.append('association')
   if u['grade']!='A'or float(u['crowd6'])>.1 or float(u['dG6'])<=5.0:why.append('crowding')
   item.append(dict(KIC=k,q=int(q),peer=p['peer'],earlier=p['assignment'],issue=' '.join(why)))
  result.extend(item)
  available=[r for r in item if not r['issue']]
  tr=[r['q']for r in available if r['earlier']=='train'];te=[r['q']for r in available if r['earlier']=='test']
  out.append(dict(KIC=k,prior=len(item),train=' '.join(map(str,tr)),test=' '.join(map(str,te)),valid=int(len(tr)>=2 and len(te)>=1),summary=' '.join(k+'='+str(v)for k,v in Counter(t for z in item for t in z['issue'].split()).items())))
 print('Allowed',sum(v['valid']for v in out),'of',len(out))
 for v in out:print(v['KIC'],v['valid'],len(v['train'].split()),len(v['test'].split()),v['summary'])
 if sys.argv[1:]==['save']:
  table(D/'risk.csv',result);table(D/'dates.csv',out)
 return result,out
if __name__=='__main__':choose()
