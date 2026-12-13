"""Read alternate photometry from discovery campaigns only, by the frozen split."""
from acquire import *
from prep import get
from astropy.io import fits
def address(e,c,kind):
 d=f'{e:09d}';p=f'c{c:02d}'
 if kind=='mast':return f'https://archive.stsci.edu/missions/k2/lightcurves/c{c}/{d[:4]}00000/{d[4:6]}000/ktwo{e}-{p}_llc.fits'
 if kind=='tpf':return f'https://archive.stsci.edu/missions/k2/target_pixel_files/c{c}/{d[:4]}00000/{d[4:6]}000/ktwo{e}-{p}_lpd-targ.fits.gz'
 if kind=='ever':return f'https://archive.stsci.edu/hlsps/everest/v2/{p}/{d[:4]}00000/{d[4:]}/hlsp_everest_k2_llc_{e}-{p}_kepler_v2.0_lc.fits'
 if kind=='sff':return 'https://archive.stsci.edu/hlsps/'+product(e,c,'_llc.fits')
 raise ValueError(kind)
def records(e,c,kind):
 if c not in sample()[int(e)].train:raise ValueError('reserved')
 u=address(e,c,kind)
 path=f'checks/{e}/{kind}_{c}.fits'+('.gz'if kind=='tpf'else'')
 b=get(path,u,retries=1)
 if not b:return
 if b.startswith(b'\x1f\x8b'):b=gzip.decompress(b)
 if not b.startswith(b'SIMPLE'):raise ValueError('not FITS')
 with fits.open(io.BytesIO(b),memmap=False)as h:
  a=h[0].header
  if a.get('KEPLERID')and int(a['KEPLERID'])!=e:raise ValueError('ID')
  if a.get('CAMPAIGN')and int(a['CAMPAIGN'])!=c:raise ValueError('campaign')
  return a,h[1].header,h[1].data.copy()
if __name__=='__main__':
 e=int(sys.argv[1])
 for c in sample()[e].train:
  for kind in sys.argv[2:]:
   z=records(e,c,kind)
   if not z:continue
   a,b,v=z;print(kind,c,[(k,a.get(k,b.get(k)))for k in ['KEPLERID','CAMPAIGN','CHANNEL','KEPMAG','CROWDSAP','BJDREFI','TIMESYS']],v.names[:25],flush=True)
