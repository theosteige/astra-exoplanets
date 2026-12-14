"""Second TIC catalog server, using ID lists only."""
from identity import *
def go():
 c={r['KIC']:r for r in read(D/'cross.csv')};s=read(D/'pairs.csv');ids=[c[v['KIC']]['TIC']for v in s]
 assert len(set(ids))==len(ids)==59
 out=[]
 for i in range(0,len(ids),30):
  rows=ids[i:i+30]
  name=f'static/strasbourg_{i}.tsv'
  params={'-source':'IV/39/tic82','-out':'TIC,GAIA,2MASS,Teff,Rad,Mass,Lum,Plx,Tmag,e_Teff,e_Rad,e_Mass,e_Lum','-out.max':110,'TIC':','.join(rows)}
  b=fetch(name,'https://vizier.cds.unistra.fr/viz-bin/asu-tsv',params,cap=160000)
  if not b or b'\nTIC\t'not in b:print('No rows');break
  v=read(D/name);assert all(w['TIC']in rows for w in v);out.extend(v)
 print('retrieved',len(out))
 if out:write(D/'tic.csv',out)
if __name__=='__main__':go()
