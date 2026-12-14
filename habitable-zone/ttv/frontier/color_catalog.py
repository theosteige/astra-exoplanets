"""Newer Gaia DR3 crossmatch. Aggregate stellar parameters only, no event rows."""
from inventory import *
import metadata
def query():
 metadata.P=Z
 keys='KIC,GaiaDR3,TIC,2MASS,plxc,e_plxc,Gmag,BP-RP,G0MAG,BP-RP0,e_G0MAG,e_BP-RP0,ExtA0,FlagCMD,ProbCMD,FlQualcuts,RUWE,FlRUWE,FlRVvar,FlNSS,FlEBKepler,FlEBGaia,FlGaiaVarBin,FlWDS,FlBinUnion,FlPhotVar,PhotVClass,_RA,_DE'
 b=fetch('gkr_red.tsv',V,{'-source':'J/A+A/696/A243/tablea1','-out':keys,'-out.max':150000,'G0MAG':'>=6.2','BP-RP0':'>1.25'},cap=32_000_000)
 assert b and b'#ERROR'not in b
 return readg()
def readg():
 p=Z/'gkr_red.tsv';assert digest(p)==load(str(p)+'.meta.json')['sha256']
 g=pd.read_csv(p,sep='\t',comment='#',dtype=str,keep_default_na=False).iloc[2:].apply(lambda q:q.str.strip())
 g=g.replace('',np.nan)
 for k in g:
  if k not in 'TIC 2MASS GaiaDR3 FlagCMD PhotVClass FlPhotVar FlQualcuts'.split():g[k]=pd.to_numeric(g[k],errors='coerce')
 return g
if __name__=='__main__':
 q=query()
 print(q.shape,len(q.KIC.unique()));print(q.FlagCMD.value_counts(dropna=False).to_dict());print(q.FlQualcuts.value_counts(dropna=False).to_dict().__str__()[:350]);print(q[['KIC','GaiaDR3','plxc','G0MAG','BP-RP0','FlagCMD','RUWE','FlBinUnion']].head(4))
