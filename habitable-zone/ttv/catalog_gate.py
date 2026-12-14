"""Validate VizieR filtering syntax exclusively on aggregate Holczer metadata."""
from catalogs import *
def run():
 for i,params in enumerate([{'KOI':'250.01|250.02|250.03','Per':'<17'}, {'KOI':'250.01,250.02,250.03','Per':'<17'},{'KOI':'250.01|250.02|250.03','Per':'>=17'},{'KOI':'250.01','Per':'<17'}]):
  b=fetch('gate%d.tsv'%i,V,{'-source':'J/ApJS/225/9/table2','-out':'KIC,KOI,Per','-out.max':'10',**params})
  if b:print(params,[v for v in b.decode().splitlines() if (not v.startswith('#') or 'ERROR'in v) and v][:10])
if __name__=='__main__':run()
