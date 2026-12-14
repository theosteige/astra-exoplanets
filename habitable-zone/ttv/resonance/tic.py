"""Retrieve the TIC 8.2 aggregate stellar entries only. Gaia DR3-lite serves as identity reference."""
from identity import *
def run():
 cc={r['KIC']:r for r in read(D/'cross.csv')};stars=read(D/'pairs.csv')
 ids=[cc[v['KIC']]['TIC']for v in stars];assert len(ids)==len(set(ids))==144
 models=[]
 for i in range(0,len(ids),50):
  n=f'static/tic_{i}.tsv'
  q={'-source':'IV/39/tic82','-out':'TIC,GAIA,2MASS,Teff,Rad,Mass,Lum,plx,Tmag,e_Teff,e_Rad,e_Mass,e_Lum,ContRatio','-out.max':180,'TIC':','.join(ids[i:i+50])}
  b=fetch(n,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',q,cap=250000)
  if not b or b'\nTIC\t'not in b:
   print('failed',i,b[-180:] if b else 'none');continue
  tmp=read(D/n);assert all(z['TIC']in ids[i:i+50] for z in tmp);models.extend(tmp)
 print('TIC',len(models),'of',len(ids))
 if models:write(D/'tic.csv',models)
if __name__=='__main__':run()
