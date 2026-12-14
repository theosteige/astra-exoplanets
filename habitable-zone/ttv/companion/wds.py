"""Identify potential wider doubles and explicit veto reasons. Aggregate last WDS separation only."""
from identity import *
def run():
 c=read(D/'static/flags.tsv');p='static/wds_aggregate.tsv'
 ix={v['WDS']:v for v in c}
 z=fetch(p,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'B/wds/wds','-out.all':'1','-out.max':500,'WDS':','.join(ix)},cap=360_000)
 if not z:return
 q=read(D/p)if b'\nrecno\t'in z else []
 if not q:
  import time
  for k in ix:
   name='static/wds_'+ix[k]['KIC']+'_id.tsv'
   b=fetch(name,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'B/wds/wds','-out.all':'1','-out.max':100,'WDS':k},cap=180_000)
   if b and b'\nrecno\t'in b:q.extend(read(D/name))
   time.sleep(.20)
 print(len(ix),len(q));print(q[0] if q else z[-270:])
 if not q:return
 defs=['FlRUWE','FlRVvar','FlNSS','FlEBKepler','FlEBGaia','FlGaiaVarBin','FlSB9','FlNEAsysnum','FlHGCAHchi2']
 out=[]
 for k,r in ix.items():
  sub=[t for t in q if t['WDS']==k];sep=min((float(t['sep2']or 0.)for t in sub),default=0.)
  extra=' '.join(v for v in defs if r[v]!='0')
  out.append(dict(KIC=r['KIC'],WDS=k,exclusions=extra,count=len(sub),min_sep2=sep,cmd=r['FlagCMD']))
 write(D/'wds.csv',out)
 print([z for z in out if z['cmd']=='Dwarf'and not z['exclusions'] and z['min_sep2']>12.])
if __name__=='__main__':run()
