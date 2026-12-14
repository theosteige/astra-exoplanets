"""Public K2 stellar priors and the EPIC/TIC crossmatch."""
from discover import *
from urllib.parse import urlencode
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
COLS='EPIC,Camp,Gaia,Kpmag,Ksmag,Jmag,Dist,E_Dist,e_Dist,AKs,KsMag,SpT,Teff,e_Teff,logg,Rstar,E_Rstar,e_Rstar,Mstar,E_Mstar,e_Mstar,_RA,_DE'
def get_hu():
 return get('hu.tsv',VIZ+urlencode({'-source':'J/ApJS/247/28/table1','-out.max':'unlimited','-out':COLS,'Rstar':'<0.760'}))
def xmatch():
 x='https://exofop.ipac.caltech.edu/tess/'
 for n in ['k2ticxmatch_README','k2ticxmatch_20210831.csv.gz']:
  get(n,x+n)
if __name__=='__main__':get_hu();xmatch()
