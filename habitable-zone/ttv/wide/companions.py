"""Triaging WDS and Gaia flags from catalog metadata only."""
from cross import *
def audit():
 ids=[v['KIC']for v in read(D/'cross.csv')if v['FlWDS']=='1' and v['FlagCMD']=='Dwarf' and not any(v[x]=='1' for x in ['FlEBKepler','FlEBGaia','FlRUWE','FlRVvar','FlNSS','FlGaiaVarBin'])]
 roots={'-source':table,'-out.all':'1','-out.max':250,'KIC':','.join(ids)}
 b=fetch('static/flags.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',roots,cap=500_000)
 if b:print([s for s in b.decode().splitlines()if '#Column'in s and any(k in s for k in ['WDS','SB9','Binary','Flag','NSS','FlRUWE','FlEB'])])
if __name__=='__main__':audit()
