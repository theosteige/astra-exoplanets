"""Public stellar summaries for the prospective short-season survey, no measurement retrieval."""
from identity import *
from pathlib import Path
cols='KIC,GaiaDR3,TIC,2MASS,plxc,e_plxc,Gmag,BP-RP,G0MAG,BP-RP0,e_G0MAG,e_BP-RP0,ExtA0,FlagCMD,ProbCMD,FlQualcuts,RUWE,FlRUWE,FlRVvar,FlNSS,FlEBKepler,FlEBGaia,FlGaiaVarBin,FlWDS,FlBinUnion,FlPhotVar,PhotVClass,_RA,_DE'
table='J/A+A/696/A243/tablea1'
def vizcluster():
 ids=[v['KIC']for v in read(D/'design.csv')]+[v['KIC']for v in read(D/'potential_controls.csv')][:12]
 out={};hosts=['vizier.cfa.harvard.edu','vizier.nao.ac.jp']
 for i in range(0,len(ids),90):
  z=ids[i:i+90];picked=False
  for idx,host in enumerate(hosts,1):
   p=f'static/vzc_{i}_{idx}.tsv'
   data=fetch(p,'https://'+host+'/viz-bin/asu-tsv',{'-source':table,'-out':cols,'-out.max':250,'KIC':','.join(z)},cap=350_000)
   if not data or b'#ERROR'in data or b'\nKIC\t'not in data:
    print('unavailable',host,str(data)[-160:],flush=True);continue
   cand=read(D/p)
   if not cand:continue
   assert len(set(a['KIC']for a in cand))==len(cand) and set(a['KIC']for a in cand)<=set(z)
   print('matches',len(cand),len(z),flush=True)
   for a in cand:out[a['KIC']]=a
   picked=True;break
  if not picked:break
 if out:write(D/'cross.csv',list(out.values()))
 return out

if __name__=='__main__':vizcluster()
