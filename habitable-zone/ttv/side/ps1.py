"""Pan-STARRS mean catalog cross-check of the foreground and donor sight lines."""
from stage import *
import public_meta
S=D/'ps1';S.mkdir(exist_ok=True);public_meta.P=S
def run():
 choose={r['KIC']for r in csv.DictReader((D/'ranking.csv').open())if r['select']=='True'}
 result={}
 for s in load(D/'scenes.json'):
  k=s['KIC']
  if k not in choose:continue
  try:
   x=dict(s['x'],KIC=k);rows=public_meta.ps1(x);fields=[]
   for row in rows:
    pos=dict(ra=row['ramean'],dec=row['decmean'])
    gap=sep(x,pos,2012.);donor=sep(s['d'],pos,2012.)
    if min(gap,donor)<4.:fields.append(dict(row,sep_x=gap,sep_d=donor))
   result[k]=sorted(fields,key=lambda r:r['sep_x'])
   print(k,[(round(o['sep_x'],2),o['ndetections'],round(float(o['imeanpsfmag']),2))for o in result[k]if o['sep_x']<4.],flush=True)
  except Exception as e:print('Failed',k,repr(e)[:120],flush=True)
 p=S/('summary_'+str(len(result))+'.json')
 if p.exists():assert load(p)==result
 else:save(p,result)
if __name__=='__main__':run()
