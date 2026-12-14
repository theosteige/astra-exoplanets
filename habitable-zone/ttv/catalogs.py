"""Fetch host metadata and prior flags only. No individual timings."""
from metadata import *
import pandas as pd
V='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def get(k,source,fields):
 p=k+'.tsv'
 b=fetch(p,V,{'-source':source,'-out':fields,'-out.max':'unlimited'})
 if b and b'#ERROR' not in b:
  d=read(k)
  print(k,len(d),list(d));return d
def read(k):
 d=pd.read_csv(P/(k+'.tsv'),sep='\t',comment='#',dtype=str).iloc[2:].copy()
 return d.apply(lambda x:x.str.strip())
if __name__=='__main__':
 get('holczer2','J/ApJS/225/9/table2','KIC,KOI,Nt,T0,Per,V,Dur,Depth,SNR')
 get('kane2','J/AJ/157/171/table2','KIC,KOI,OvRat,KOIprt,f_KOIprt')
