"""Sector 111 calibrated frames were public in the live MAST listing before discovery."""
from common import *
import tess_stars2px
def extend():
 t=pd.read_csv('stars.csv')
 s=pd.read_csv('sectors.csv')
 if (s.sector==111).any():return
 v=tess_stars2px.tess_stars2px_function_entry(t.tic.to_numpy(),t.ra.to_numpy(),t.dec.to_numpy(),trySector=111)
 ff=pd.DataFrame({'tic':v[0],'sector':v[3],'camera':v[4],'ccd':v[5],'x':v[6],'y':v[7]})
 ff=ff[ff.sector==111].drop_duplicates(['tic','sector']);ff['was_used']=False
 print('S111 hosts',len(ff))
 s=pd.concat([s,ff],ignore_index=True).sort_values(['tic','sector'])
 have=t.tic.isin(ff.tic)
 for k in ['n','extra','recent']:t.loc[have,k]+=1
 s.to_csv('sectors.csv',index=False);t.to_csv('stars.csv',index=False)
if __name__=='__main__':extend()
