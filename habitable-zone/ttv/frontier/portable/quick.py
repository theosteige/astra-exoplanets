"""Print dynamic discovery status without opening any withheld data."""
from pathlib import Path
import json,sys,csv
from math import sqrt
Z=Path(__file__).resolve().parent
def load(p):return json.loads(p.read_text())
def run(n=12):
 with (Z/'roster.csv').open()as f:r={int(v['KIC']):v for v in csv.DictReader(f)}
 source=load(Z/'local.json')
 rows=[];b=[];hist=[]
 for name in (Z/'scan').glob('*.json'):
  s=load(name);k=s['KIC'];v=r[k]
  if v['category']=='control':continue
  hist.append((s['dip'][0]['rank'],s['bright'][0]['rank']))
  for typ in ['dip','bright']:
   peak=None
   for j,u in enumerate(s[typ]):
    if float(v['rv'])*.93>u['P']or float(v['em'])*1.07<u['P']:continue
    if not u['depth']>0:continue
    rad=109.076*float(v['R'])*sqrt(u['depth']*1e-6)
    if rad>3.3:continue
    lim=min(u['rank'],u['loo']+.84)
    period=u['P'];pi=float(v['rv']);po=float(v['em'])
    fm=next((round(w,5)for w in source['dr25_tce'][str(k)]if abs(period/w-round(period/w))<.0015),None)
    row=(lim,s['index'],k,u['P'],u['d']*24,u['n'],rad,u['rank'],u['loo'],u['raw'],s['bright'if typ=='dip'else'dip'][0]['rank'],pi,po,j+1,fm)
    if peak is None or row>peak:peak=row
   if peak is not None:(rows if typ=='dip'else b).append(peak)
 if not rows:return
 print('Stars',len(hist),'top counts',[(threshold,sum(x>=threshold for x,y in hist),sum(y>=threshold for x,y in hist))for threshold in [6.,7.,8.,10.]])
 for sign,lst in [('D',rows),('B',b)]:
  print('sign idx   KIC        P        dur   N  Rp   score    LOO   raw  other   HZ         no.  TCE')
  for lim,ii,k,p,d,nev,rad,rank,loo,raw,other,pi,po,j,fm in sorted(lst,reverse=True)[:n if sign=='D'else min(5,n)]:
   print(f'{sign}   {ii:3} {k:8} {p:10.5f} {d:4.2f} {nev:3} {rad:4.2f} {rank:6.2f} {loo:6.2f} {raw:6.2f} {other:6.2f} {pi:5.1f}-{po:5.1f} {j:2} {fm or ""}')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
