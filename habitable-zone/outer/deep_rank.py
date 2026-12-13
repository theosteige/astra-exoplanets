"""Prospective discovery cut. Use both signs. Keep known-clock flags and near-alias diagnostics."""
from pathlib import Path
import json,math,csv,collections,sys
from overlap import read,digest
D=Path('deeper')
def save(path,rows):
 with (D/path).open('w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def references():
 refs=collections.defaultdict(list)
 for r in read(D/'references.csv'if (D/'references.csv').is_file() else 'reference_periods.csv'):
  p=float(r['p']);e=float(r['e']or'nan')
  if p>0:refs[int(r['tic'])].append((p,e,r['ref']))
 return refs
def match(row,refs):
 hits=[]
 p=row['p'];ev=json.loads(row['details']);dur=row['hours']/24.
 for pr,er,src in refs:
  scale=p/pr;fac=max(1,round(scale)) if scale>=1 else 1/max(1,round(1./scale))
  rel=abs(scale/fac-1.)
  diffs=[abs(math.remainder(x['btjd']-er,pr))/dur for x in ev]
  count=sum(dx<.80 for dx in diffs);num=sum(dx<.80 and x['z1']>=2. for dx,x in zip(diffs,ev))
  tied=(rel<.00015 or (rel<.001 and count>=2)or(count>=3 and count>=len(ev)*.75)or(num>=3 and num>=row['ntwo']*.75))
  if tied or rel<.002 or count>=2:
   hits.append((int(tied),num,count,-rel,src,pr,fac))
 if not hits:return '',False
 tied,num,count,neg,src,pr,fac=max(hits)
 return f'{src}@{pr:.7f}x{fac:.3f} err{-neg:.7f} n{count} strong{num}',bool(tied)
def selection(row):
 return (row['zc']>=5.5 and row['leave']>=4. and row['sap_z']>=4.65 and row['sap_dl']>0 and row['sap_leave']>=3.3
         and row['cover']>=.70 and row['side']>=.15 and row['nvis']>=3 and row['ntwo']>=3 and .25<=row['rr']<=2.6 and row['ntest']>0)
def load():
 a=[];refs=references();count=0;ct=collections.Counter();inventory=[]
 for f in sorted((D/'survey').glob('*.json')):
  survey=json.loads(f.read_bytes());tic=survey['tic']
  inventory.append(dict(tic=tic,sha256=digest(f),utc=survey['utc'],sectors=' '.join(map(str,survey['sectors'])),n_screen=len(survey['screen']),n_peaks=len(survey['peaks'])))
  count+=1
  for j,x in enumerate(survey['screen']):
   ct['screen']+=1;m,prior=match(x,refs[tic]);take=selection(x)
   if take:ct['cuts']+=1
   ok=bool(take and not prior and tic!=230741378)
   if ok:ct['unflagged']+=1
   a.append(dict(idx=j,usable=ok,preliminary=take,tied=prior,known=m,nref=len(refs[tic]),**x))
 return count,a,ct,inventory
def run():
 n,x,ct,inv=load();print('finished inputs',n,dict(ct))
 x=sorted(x,key=lambda v:-v['zc'])
 for r in x:
  if not r['preliminary']:continue
  print('*' if r['usable']else'-',r['tic'],int(r['sign']),round(r['p'],6),round(r['zc'],2),round(r['sap_z'],2),round(r['rr'],2),r['ntest'],r['nref'],r['known'])
 if '--save'in sys.argv:
  assert n==len(read(D/'stars.csv'))and not (D/'prospective/freeze.json').exists()
  assert all(r['nref'] for r in x if r['usable'])
  save('source_index.csv',inv)
  save('screen.csv',x)
if __name__=='__main__':run()
