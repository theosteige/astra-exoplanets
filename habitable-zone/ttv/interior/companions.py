"""Triaging WDS and Gaia flags from catalog metadata only."""
from cross import *
def audit():
 ids=[v['KIC']for v in read(D/'cross.csv')if v['FlWDS']=='1']
 roots={'-source':table,'-out.all':'1','-out.max':250,'KIC':','.join(ids)}
 b=fetch('static/flags.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',roots,cap=500_000)
 if b:print([s for s in b.decode().splitlines()if '#Column'in s and any(k in s for k in ['WDS','SB9','Binary','Flag','NSS','FlRUWE','FlEB'])])
 p='static/wds_9390653.tsv';root=next(v for v in read(D/'design.csv')if v['KIC']=='9390653')
 b=fetch(p,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'B/wds/wds','-out.all':'1','-out.max':200,'-c':root['ra']+' '+root['dec'],'-c.rs':65},cap=150_000)
 if b:print(b[-550:])
if __name__=='__main__':audit()
