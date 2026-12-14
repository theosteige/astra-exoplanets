"""Resolve TIC v8.2 aliases for selected NGTS catalog matches without opening any photometry."""
import json,os,sys,io,hashlib,gzip,numpy as np,pandas as pd
from pathlib import Path
D=Path(__file__).resolve().parent;H=D.parent/'horizons'
sys.path.insert(0,str(H))
from catalogues import tap,M
def matches():
 m=pd.read_csv(H/'matches.csv',dtype={'source_id':'int64'})
 d=pd.read_csv(H/'stars.csv.gz')
 return m[m.tag=='NGTS'].merge(d,on='source_id',validate='1:1').sort_values('source_id')
def names():
 d=matches()
 assert len(d)==509 and d.name_2mass.nunique()==len(d)
 for n in range(0,len(d),60):
  vals=d.iloc[n:n+60].name_2mass.tolist()
  terms=','.join("'"+s+"'"for s in vals)
  query='SELECT TIC,GAIA,"2MASS",RAJ2000,DEJ2000,Tmag FROM "IV/39/tic82" WHERE "2MASS" IN ('+terms+')'
  b=tap('CDS',f'tic_ngts_{n:03}',query);print(n,len(b),b[:100],flush=True)
  if b.startswith(b'<')or '--pilot'in sys.argv:return
if __name__=='__main__':names()
