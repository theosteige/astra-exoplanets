"""Fetch public contrast products, SVO TESS throughput and STScI PHOENIX models.
Record the provenance of each retrieved object. No authentication or upload.
"""
from httpdata import *
from astropy.io import fits
import numpy as np,io
SP=Path('data/hip8152/contrast')
PC=Path('results/hip8152/contrast')
PC.mkdir(parents=True,exist_ok=True)
G='https://ssb.stsci.edu/trds/grid/phoenix/phoenixm00/'
TEMPS=[2400,2600,2800,3000,3200,3400,3500,3600,3700,3800,4000,4200,4400,4600,4800,5000,5200,5400,5600,5800,6000,6500,7000,8000,9000]
def fetch(key):
    if key=='tess':
        document('https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=TESS/TESS.Red',SP/'tess.xml',lambda b:b'VOTABLE' in b)
    elif key in ['index.html','AA_README']:
        document(G+('' if key=='index.html' else key),SP/key,lambda b:len(b)>50)
    elif key=='dwarf':
        document('https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt',SP/'dwarf.txt',lambda b:b'Mamajek' in b)
    elif key.startswith('phx'):
        p='phoenixm00_'+key[3:]+'.fits'
        if p not in (SP/'index.html').read_text():print('not tabulated',p);return
        b=document(G+p,SP/p,lambda b:b[:6]==b'SIMPLE' and len(b)%2880==0)
        with fits.open(io.BytesIO(b)) as h:
            t=h[1].data
            print(key,'size',len(b),'rows',len(t),'g45,g50 medians',*[round(np.median(t[k][(t['WAVELENGTH']>7000)&(t['WAVELENGTH']<9000)])) if k in t.names else 'none' for k in ('g45','g50')],flush=True)
    elif key.startswith('exo'):
        f=next(a for a in json.load(open('ref/hip8152_fop.json'))['files'] if a['fid']==key[3:])
        name=f['fname'];assert Path(name).name==name and name.endswith(('.fits','.pdf'))
        url='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+key[3:]
        b=document(url,SP/name,lambda b:b[:6]==b'SIMPLE' if name.endswith('.fits') else b[:4]==b'%PDF')
        print(key,name,len(b),flush=True)
    else:raise ValueError(key)
if __name__=='__main__':
    fetch('index.html')
    keys=['tess','AA_README','dwarf']+['exo'+str(k) for k in (79274,79278,61253,61252,6124,20911,20627)]+['phx'+str(k) for k in TEMPS]
    print('failed',parallel(fetch,keys,2))

