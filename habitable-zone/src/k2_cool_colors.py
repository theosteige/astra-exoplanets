"""Static optical star colors for the C12 and C2 lead review. No epochs or transit data."""
from public_records import fetch, Path,urlencode
import pandas as pd
def read(ep,g):
    d=Path('refs/gaia_fields')/str(ep)
    a=pd.read_csv(d/'sources.csv',dtype={'source_id':str}).set_index('source_id').loc[str(g)]
    for release in ['dr2','dr1']:
        url='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/'+release+'/mean.csv?'+urlencode(dict(ra=a.ra,dec=a.dec,radius=8./3600.,columns='[objID,raMean,decMean,nDetections,gMeanPSFMag,gMeanPSFMagErr,rMeanPSFMag,rMeanPSFMagErr,iMeanPSFMag,iMeanPSFMagErr,zMeanPSFMag,yMeanPSFMag]'))
        x=fetch(d/(release+'ps1.csv'),url)
        print(ep,release,x[:350] if x else 'unavailable',flush=True)
    for name,table,params in [('sdss','V/154/sdss16','objID,RA_ICRS,DE_ICRS,clean,mode,class,gmag,e_gmag,rmag,e_rmag,imag,e_imag,zmag,e_zmag'),('ps1','II/349/ps1','objID,RAJ2000,DEJ2000,Qual,Ns,Nd,gmag,e_gmag,rmag,e_rmag,imag,e_imag,zmag,e_zmag,ymag,e_ymag')]:
        url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':table,'-c':f'{a.ra} {a.dec:+.9f}','-c.rs':'8','-out.all':'','-out.max':'30'})
        x=fetch(d/(name+'_all.tsv'),url)
        if x:print(ep,name,[s.decode().strip()for s in x.splitlines()if s and s[0:1]!=b'#'][-2:],flush=True)
if __name__=='__main__':
    for ep,g in [(245940514,2436606380916952704),(205961768,2596630265296144384)]:
        read(ep,g)

