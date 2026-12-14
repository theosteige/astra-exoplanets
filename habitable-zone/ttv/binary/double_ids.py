"""Static WDS identifiers and aggregate contrasts for all explicitly identified pair candidates."""
from identity import *
def run():
 roots=[z for z in read(D/'cross.csv')if z['WDS']]
 notes=[]
 for z in roots:
  k=z['KIC'];name='static/wds_'+k+'_id.tsv'
  b=fetch(name,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'B/wds/wds','-out.all':'1','-out.max':100,'WDS':z['WDS']},cap=180000)
  assert b and b'\nrecno\t'in b
  for x in read(D/name):
   assert x['WDS']==z['WDS']
   notes.append(dict(KIC=k,**x))
 write(D/'wds.csv',notes)
if __name__=='__main__':run()
