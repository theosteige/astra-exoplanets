"""Restricted Campaign 6 diagnostics for EPIC 212563850 and 212563954."""
from pathlib import Path
import csv,io,json,gzip,math
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
import warnings
from check_products import address
from acquire import sample,stamp,session,sha,write,A
from optics_plan import pin
from optics_timing import OUT
from rank_k2 import stellar
from prep import get

E=212563850;N=212563954;HOSTS=(E,N)
F=OUT/'single';PLAN=F/'plan.json'
def plan():
 x=next(x for x in csv.DictReader((OUT/'singles.csv').open())if int(x['epic'])==E and int(x['sign'])==1)
 assert int(x['campaign'])==6
 for e in HOSTS:
  assert sample()[e].train==(6,)and sample()[e].test==(17,)
 result=dict(utc=json.loads(PLAN.read_bytes())['utc']if PLAN.exists()else stamp(),
  clock=x,source=sha((OUT/'singles.csv').read_bytes()),
  discoveries=[dict(epic=e,c=6,url=address(e,6,'tpf'))for e in HOSTS],
  design='The K2SFF, FCOR and PDCSAP discovery exposures were already searched. A shared 5.6-hour feature near BKJD 2459.243 requires localization and motion correction. Use the primary K2 C6 pixel stamp first. Add the secondary stamp only for incomplete coverage. Compare the two candidate source positions at the single and at the known 14.311-day events. Use control and inverted-sign epochs for calibration. No C17 visits or external archive data.')
 pin(PLAN,(json.dumps(result,indent=2)+'\n').encode())
 print(sha(PLAN.read_bytes()),flush=True)

def pixels(pin0,e=E):
 m=json.loads(PLAN.read_bytes())
 if sha(PLAN.read_bytes())!=pin0 or e not in HOSTS or sample()[e].train!=(6,):raise ValueError('protected visit')
 row=next(x for x in m['discoveries']if x['epic']==e)
 assert row['url']==address(e,6,'tpf') and row['c']==6
 path=Path('optics')/f'{e}_c06_tpf.fits.gz';u=row['url']
 path0=A/path;meta=path0.with_suffix('.gz.json')
 if not path0.is_file():
  with session().get(u,stream=True,timeout=(12,65))as r:
   r.raise_for_status();b=r.raw.read(25*1024*1024+1)
   if len(b)>25*1024*1024 or not b.startswith(b'\x1f\x8b'):raise ValueError('unexpected stamp')
  write(path0,b);write(meta,(json.dumps(dict(url=u,lock=pin0,utc=stamp(),sha256=sha(b),size=len(b)))+'\n').encode())
 q=json.loads(meta.read_bytes());assert q['lock']==pin0 and q['url']==u and q['sha256']==sha(path0.read_bytes())
 with fits.open(path0,memmap=False)as h:
  a,b,d=h[0].header,h[1].header,h[2].header
  assert a['KEPLERID']==e and a['CAMPAIGN']==6 and b['TIMESYS']=='TDB'and b['BJDREFI']==2454833
  x=h[1].data;tp=np.nanmedian(x['TIME']);year=Time(tp+2454833.,format='jd',scale='tdb').jyear
  with warnings.catch_warnings():
   warnings.simplefilter('ignore',FITSFixedWarning);w=WCS(d,naxis=2)
  pos=[]
  for star in HOSTS:
   info=stellar()[star];ra,dec,pra,pdec=map(float,[info[k]for k in ['ra','dec','pmRA','pmDEC']])
   # TIC positions are J2000, unlike Gaia DR3 positions.
   coord=(ra+pra*(year-2000.)/(3.6e6*np.cos(np.deg2rad(dec))),dec+pdec*(year-2000.)/3.6e6)
   xy=w.all_world2pix([coord],0)[0]
   pos.append(dict(epic=star,sky=coord,xy=xy.tolist()))
  q.update(epoch=float(year),positions=pos,module=int(a['MODULE']),output=int(a['OUTPUT']),channel=int(a['CHANNEL']))
  f=F/f'pixel_{e}.json'
  if not f.is_file():write(f,(json.dumps(q,indent=2)+'\n').encode())
  else:assert json.loads(f.read_bytes())['sha256']==q['sha256']
  return x.copy(),d.copy(),h[2].data.copy(),q
if __name__=='__main__':
 import sys
 if len(sys.argv)==1:plan()
 else:
  x,h,ap,m=pixels(sys.argv[1]);print(m)
  median=np.nanmedian(x['FLUX'][x['QUALITY']==0],axis=0);print(np.round(median))
