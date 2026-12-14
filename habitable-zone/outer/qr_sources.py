"""Public catalogue and publisher metadata, no epoch tables."""
from qr_nasa import *
def scan():
    base='J/A+A/696/A101'
    urls=[f'https://cdsarc.cds.unistra.fr/ftp/{base}/ReadMe',f'https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/{base}?format=html&tex=true',f'https://vizier.cfa.harvard.edu/viz-bin/VizieR-2?-source=J%2FA%2BA%2F696%2FA101',
        f'https://vizier.cfa.harvard.edu/viz-bin/Cat?J/A%2bA/696/A101',f'https://cdsarc.u-strasbg.fr/ftp/{base}/ReadMe',
        'https://vizier.cfa.harvard.edu/viz-bin/VizieR-2?-source=2025A%26A...696A.101K',
        'https://dc.g-vo.org/rr/q/lp/custom/CDS.VizieR/J/A%2bA/696/A101']
    out=[]
    for url in urls:
        d,b=get(url,timeout=12);txt=b.decode(errors='ignore')
        print(url.split('/')[2],d.get('status'),len(b),'got ref',any(x in txt for x in ['G 261-6','Kossakowski','G 192-15','CARMENES']),len(table_rows(b)),flush=True)
        out.append(d);time.sleep(.35)
    jwrite(Q/'cds.json',out)
if __name__=='__main__':scan()
