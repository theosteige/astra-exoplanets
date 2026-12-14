"""Compile primary and neighbor IDs from static GAVO cone and motion matches."""
from identity import *
def generate():
 targets={t['KIC']for t in read(D/'object_scope.csv')if not int(t['control'])}
 grouped={};near=[]
 for p in [D,D.parent/'innerguard']:
  for v in read(p/'screen.csv'):
   k=v['KIC']
   if k in targets:
    assert v['ranked']=='1'and k not in grouped
    grouped[k]={t:v[t]for t in ['TIC','GaiaDR3','tm','ra','dec','pmra','pmdec']}
  for r in read(p/'field.csv'):
   if r['host']not in targets:continue
   if float(r['sep_min'])<125. or float(r['G'])<17.:
    near.append(r)
 assert len(grouped)==19
 aliases={a['GaiaDR3']:a['host']for a in near}
 assert len(aliases)==len(near)and all(aliases[v['GaiaDR3']]==k for k,v in grouped.items())
 save(D/'alias_sample.json',grouped)
 write(D/'sample_field.csv',near)
 print('Gaia identifiers',len(grouped),len(near))
if __name__=='__main__':generate()
