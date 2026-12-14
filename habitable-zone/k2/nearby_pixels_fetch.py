"""Fetch two K2 discovery-pixel stamps after locking the exploratory apertures."""
from nearby_compare import ROOT,selection,roster,PINS,address
from acquire import A,stamp,sha,write,session
from pathlib import Path
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import sys,io,gzip,json,numpy as np
F=ROOT/'pixels';LOCK=F/'plan.json'
CASES={248867836:14,201519671:1}

def prepare():
 rows=[]
 for e,c in CASES.items():
  r=roster()[e];assert r.train==(c,)and c not in r.test
  v=next(z for z in selection()if z['epic']==e and z['camp']==c and z['sign']==1)
  rows.append(dict(**v,url=address(e,c,'tpf')))
 t=json.loads(LOCK.read_bytes())['utc']if LOCK.exists()else stamp()
 m=dict(utc=t,alternate_list=PINS,discovery=rows,
  purpose='Same-campaign data only. Explore roll and aperture dependence on published Kepler pixels. No credit as a held-out trial.',
  apertures='Default pipeline mask and fixed or pointing-following radii of 1.2, 1.7, 2.25, 2.8 pixels referenced to the motion-corrected star. For sensitivity to residual background include a frame-level local sky estimate where possible. Report all successful extractions for both targets, with depth, motion stress and shifted phase controls.')
 b=(json.dumps(m,indent=2)+'\n').encode()
 if LOCK.exists():assert b==LOCK.read_bytes()
 else:write(LOCK,b)
 print(sha(b))
def load(e,pin):
 if sha(LOCK.read_bytes())!=pin:raise ValueError('unexpected plan')
 m=json.loads(LOCK.read_bytes())
 v=next(z for z in m['discovery']if z['epic']==e)
 c=v['camp'];r=roster()[e]
 if (c!=CASES[e] or r.train!=(c,)or c in r.test or v['url']!=address(e,c,'tpf')):raise ValueError('protected visit')
 p=A/'nearby_check'/f'{e}_{c}.tpf.fits.gz';info=p.with_suffix('.json')
 if p.is_file()and info.is_file():
  b=p.read_bytes();q=json.loads(info.read_bytes());assert q['sha256']==sha(b)and q['lock']==pin
 else:
  u=v['url'];limit=18*1024*1024
  with session().get(u,stream=True,timeout=(12,70),headers={'Accept-Encoding':'identity'}) as res:
   res.raise_for_status()
   if int(res.headers.get('Content-Length','0'))>limit:raise ValueError('large stamp')
   b=res.raw.read(limit+1)
  if len(b)>limit or not b.startswith(b'\x1f\x8b'):raise ValueError('unexpected stamp')
  q=dict(epic=e,campaign=c,url=u,lock=pin,utc=stamp(),size=len(b),sha256=sha(b))
  write(p,b);write(info,(json.dumps(q)+'\n').encode())
 with fits.open(io.BytesIO(gzip.decompress(b)),memmap=False)as h:
  assert int(h[0].header['KEPLERID'])==e and int(h[0].header['CAMPAIGN'])==c
  assert h[1].header['BJDREFI']==2454833 and h[1].header['TIMESYS']=='TDB'
  a=h[1].data;t=a['TIME'].astype(float);f=a['FLUX'].astype(float);flags=a['QUALITY'].astype(int)
  x=a['POS_CORR1'].astype(float);y=a['POS_CORR2'].astype(float);aperture=h[2].data.astype(int)
  epoch=Time(np.nanmedian(t)+2454833.,format='jd',scale='tdb').jyear
  pos=[float(r.ra)+(epoch-2016.)*float(r.pmra)/(3.6e6*np.cos(np.deg2rad(float(r.dec)))),float(r.dec)+(epoch-2016.)*float(r.pmdec)/3.6e6]
  xy=WCS(h[2].header).all_world2pix([pos],0)[0]
  q.update(pos=pos,xy=xy.tolist(),epoch=float(epoch),xdim=f.shape[2],ydim=f.shape[1])
  return t,f,flags,x,y,aperture,xy,v,q
if __name__=='__main__':
 if len(sys.argv)==1:prepare()
 else:
  for e in CASES:
   t,f,flags,x,y,ap,xy,v,q=load(e,sys.argv[1]);print(e,q,flush=True)
   a=np.nanmedian(f[(flags==0)&np.isfinite(t)],axis=0)
   print('centroid peak',np.unravel_index(np.nanargmax(a),a.shape),a.shape,np.round(np.nanmax(a),2),np.sum((ap&2)!=0),flush=True)
