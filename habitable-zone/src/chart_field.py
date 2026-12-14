"""Static pre-test field inventory through VizieR. Select no velocity, epoch or time-series fields."""
from public_records import fetch,urlencode,Path,sys,csv,ThreadPoolExecutor
ROOT=Path('refs/fields')
def viz(label,ra,dec,r=150):
    st=ROOT/str(label)
    tabs={'gaia':('I/355/gaiadr3','Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,Gmag,BPmag,RPmag,RUWE,IPDfmp,VarFlag,NSS,Teff,Dist,A0'),
          'tic':('IV/39/tic82','TIC,GAIA,RAJ2000,DEJ2000,2MASS,Tmag,Teff,Rad,Mass,logg'),
          'twomass':('II/246/out','2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,Cflg,Bflg'),
          'wise':('II/328/allwise','AllWISE,RAJ2000,DEJ2000,W1mag,W2mag,W3mag,W4mag,ex,ccf,qph'),
          'nsc':('II/367/vhs_dr5','SrcID,RAJ2000,DEJ2000,Yap3,Jap3,Hap3,Ksap3')}
    def item(k):
        tag,cols=tabs[k]
        pars={'-source':tag,'-c':f'{float(ra):.9f} {float(dec):+.9f}','-c.rs':str(float(r)),'-out.add':'_r','-out':cols,'-out.max':'3000','-sort':'_r'}
        for site in ['vizier.cfa.harvard.edu','vizier.cds.unistra.fr']:
            url='https://'+site+'/viz-bin/asu-tsv?'+urlencode(pars)
            b=fetch(st/(k+'.tsv'),url)
            if b:break
        if not b:return
        data=[l for l in b.decode().splitlines()if l.strip()and not l.startswith('#')]
        if len(data)<4:print('empty',k,b[-160:]);return
        S=list(csv.DictReader([data[0]]+data[3:],delimiter='\t'))
        for row in S:
            for col in row:row[col]=row[col].strip()
        print(k,len(S),S[0],flush=True)
        with (st/(k+'.csv')).open('w')as f:
            writer=csv.DictWriter(f,fieldnames=list(S[0]));writer.writeheader();writer.writerows(S)
    with ThreadPoolExecutor(2)as p:list(p.map(item,tabs))
if __name__=='__main__':viz(*sys.argv[1:])
