"""Tentative three grades for metadata-only inventory. This file never requests photometry."""
from propose import *
def focus():
 targets={v['KIC']:v for v in rows(D/'targets.csv')};guards={v['KIC']:v for v in rows(D/'guards.csv')}
 pool=[];near=json.loads((D/'near.json').read_text())
 for x in rows(D/'screen.csv'):
  k=x['KIC'];selected=''
  direct=x['viable']=='True'
  likely=x['astrometry']=='True'and x['physical']=='True'
  if direct:selected='A'
  elif likely and int(x['nknown'])>=2 and float(x['z16'])>=3.5 and float(x['crowd6'])<.12:
   selected='B'
  elif likely and float(x['z16'])>=10.5 and float(x['dG6'])>=2.8 and float(x['dG3'])>=4.0 and float(x['crowd6'])<.10:selected='C'
  if not selected:continue
  assert int(guards[k]['conflict'])==0
  s=targets[k]
  z=near[k];n=max([w['ratio'] for w in z if w['sep']<8.],default=0.)
  pool.append(dict(**x,grade=selected,ra=s['ra'],dec=s['dec'],ti=s['ti'],estimated_close_8=n))
 publish('pool.csv',pool)
 for grade in ['A','B','C']:
  m=[x for x in pool if x['grade']==grade]
  print(grade,len(m),'KOI',sum(int(x['nknown'])>0 for x in m),'multi',sum(int(x['nknown'])>1 for x in m),'TESS',sum(int(x['tess_flag'])for x in m),'nQ',sum(int(x['nq'])for x in m),'rocky proxy',sum(float(x['z16'])>=11 for x in m))
  print([x['KIC']for x in m])
if __name__=='__main__':focus()
