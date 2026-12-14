"""Repeat static crossmatch when a VizieR node returns a valid but empty resource marker."""
from identity import *
def acquire():
 wanted={v['KIC']for v in read(D/'pairs.csv')}
 args=json.loads((D/'static/cross.tsv.meta.json').read_text())['params']
 args['KIC']=','.join(sorted(wanted,key=int))
 for mirror in ['vizier.cds.unistra.fr','vizier.cfa.harvard.edu','vizier.u-strasbg.fr']:
  tag='static/cross_'+mirror+'.tsv'
  b=fetch(tag,'https://'+mirror+'/viz-bin/asu-tsv',args,cap=400000)
  if not b or b'#ERROR'in b or b'#Column'not in b:continue
  rows=read(D/tag)
  print('found',len(rows),'missing',wanted-set(m['KIC']for m in rows),flush=True)
  if wanted==set(m['KIC']for m in rows):write(D/'cross.csv',rows);return
 raise ValueError('identity missing')
if __name__=='__main__':acquire()
