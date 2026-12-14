"""Metadata-only source crosswalk for non-red DR3 and wider systems."""
from propose import *
import metadata_fetch as m
GKR='J/A+A/696/A243/tablea1'
V='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def identify():
 m.P=D/'field';m.P.mkdir(exist_ok=True)
 stars=list(rows(D/'metadata.csv'));missing=[x['KIC']for x in stars if not x['GaiaDR3']or not x['TIC']]
 cols='KIC,GaiaDR3,TIC,2MASS,plxc,e_plxc,Gmag,BP-RP,G0MAG,BP-RP0,e_G0MAG,e_BP-RP0,ExtA0,FlagCMD,ProbCMD,FlQualcuts,RUWE,FlRUWE,FlRVvar,FlNSS,FlEBKepler,FlEBGaia,FlGaiaVarBin,FlWDS,FlBinUnion,FlPhotVar,PhotVClass,_RA,_DE'
 args={'-source':GKR,'-out':cols,'-out.max':200,'KIC':','.join(missing)}
 name='gkr_more.tsv';a=m.fetch(name,V,args,cap=400_000)
 if not a or b'#ERROR'in a:
  print('error',str(a)[:120]);return
 b=list(rows(m.P/name))
 print('input',len(missing),'returned',len(b),'remaining',sorted(set(missing)-set(x['KIC']for x in b)))
 assert len(b)==len(set(x['KIC']for x in b))and set(x['KIC']for x in b)<=set(missing)
 old={x['KIC']:x for x in rows(T/'frontier/gkr_red.tsv')if x['KIC']in {a['KIC']for a in stars}}
 old.update({x['KIC']:x for x in b})
 out=[]
 for s in stars:
  k=s['KIC'];r=old.get(k,{})
  for col in ('TIC','GaiaDR3','2MASS','Gmag','BP-RP','FlagCMD','FlEBGaia','FlEBKepler','FlNSS','FlBinUnion','PhotVClass','FlGaiaVarBin','FlRVvar','FlWDS','FlRUWE','FlQualcuts','G0MAG','BP-RP0','ExtA0'):
   if col in r:s[col]=r[col]
  s['ruwe3']=r.get('RUWE');s['dr3_ra']=r.get('_RA');s['dr3_dec']=r.get('_DE')
  out.append(s)
 publish('stars.csv',out)
if __name__=='__main__':identify()
