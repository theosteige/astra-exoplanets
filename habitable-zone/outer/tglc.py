"""Discovery-only TGLC supplement for visits lacking QLP and a TESS-SPOC product."""
import csv,json,os,re,math,sys,hashlib,io,datetime,collections,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import fallback
P=Path(os.environ['P']); ROOT=Path('tglc_data')
def rows(p):
 with open(p,newline='')as f:yield from csv.DictReader(f)
def mapping():
 ident={}
 for r in rows(P/'results/ps_compact.csv'):
  if r['tic'] and r['gaia_dr3_id']:
   try:ident[int(r['tic'])]=int(r['gaia_dr3_id'].split()[-1])
   except ValueError:pass
 for path in ['raven_nsfp09_table.csv.dat','raven_val_rp8_table.csv.dat']:
  for r in rows(P/'ref'/path):
   if r['ticid'] and r['gaia_dr3'].isdecimal():ident[int(r['ticid'])]=int(r['gaia_dr3'])
 if Path('additional_dr3.csv').is_file():
  for r in rows('additional_dr3.csv'):ident.setdefault(int(r['tic']),int(r['gaia']))
 return ident
def plan():
 assert fallback.digest(Path('split.csv').read_bytes())==json.load(open('split.sha256.json'))['split.csv']
 m=mapping();h={int(r['tic']):r for r in rows('target_list.csv')};a=[];fail=[]
 for r in rows('split.csv'):
  if r['discovery']!='True' or r['role']!='discovery' or r['method']!='qlp':continue
  t,s=int(r['tic']),int(r['sector'])
  if s>55 or not Path('observations',str(t),f'{s:03d}.absent').is_file() or Path('supplemental',str(t),f'{s:03d}.npz').is_file():continue
  g=m.get(t)
  if not g:fail.append(t);continue
  if (Path('../ffi/train')/f'{g}.npz').is_file():continue
  row=h[t]
  a.append(dict(tic=t,gaia=g,sector=s,cam=int(r['camera']),ccd=int(r['ccd']),ra=row['ra'],dec=row['dec'],tmag=row['tmag'],host=row['name']))
 a.sort(key=lambda r:float(r['tmag']))
 with open('tglc_plan.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=a[0].keys());w.writeheader();w.writerows(a)
 print('available metadata',len(a),'visits',len(set(x['tic']for x in a)),'hosts','missing',len(fail),len(set(fail)),flush=True)
 print('without DR3',sorted(set(fail))[:9],flush=True)
 return a
def getone(r):
 import numpy as np
 from astropy.io import fits
 t,s,g,c,h=[int(r[k])for k in ('tic','sector','gaia','cam','ccd')]
 assert 1<=s<=55
 dest=ROOT/str(t)/f'{s:03d}.npz'
 if dest.exists():return 'cached'
 if dest.with_suffix('.absent').exists():return 'absent'
 dest.parent.mkdir(exist_ok=True,parents=True)
 tid=str(g)[:14].zfill(16);path='/'.join(tid[i:i+4]for i in range(0,16,4))
 url=f'https://archive.stsci.edu/hlsps/tglc/s{s:04d}/cam{c}-ccd{h}/{path}/hlsp_tglc_tess_ffi_gaiaid-{g}-s{s:04d}-cam{c}-ccd{h}_tess_v1_llc.fits'
 try:
  rr=fallback.ses().get(url,timeout=(9,45))
  if rr.status_code==404:
   dest.with_suffix('.absent').write_text(json.dumps(dict(utc=fallback.utc(),url=url,code=404)));return 'absent'
  rr.raise_for_status();b=rr.content
  assert b.startswith(b'SIMPLE')and len(b)%2880==0
  with fits.open(io.BytesIO(b),memmap=False)as f:
   q=f[0].header;u=f[1].header
   assert int(q['GAIADR3'])==g and int(q['SECTOR'])==s and int(q['CAMERA'])==c and int(q['CCD'])==h
   assert int(u['BJDREFI'])==2457000 and u['TIMESYS']=='TDB'
   ra,dec=float(r['ra']),float(r['dec'])
   offset=3600*math.hypot((float(q['RA_OBJ'])-ra)*math.cos(math.radians(dec)),float(q['DEC_OBJ'])-dec)
   if str(q.get('TICID','')).isdigit():assert int(q['TICID'])==t,('TIC mismatch',q['TICID'])
   assert offset<5.0,('offset',offset)
   data=f[1].data
   t0,psf,aper=[data[k].astype('d')for k in ['time','cal_psf_flux','cal_aper_flux']]
   good=(data['TESS_flags']==0)&(data['TGLC_flags']==0)&np.isfinite(t0+psf+aper)&(psf>0)&(aper>0)
   if good.sum()<50:return 'too_few'
   tmp=io.BytesIO();np.savez(tmp,t=t0[good].astype('<f8'),f=psf[good].astype('<f4'),raw=aper[good].astype('<f4'))
   m=dict(utc=fallback.utc(),tic=t,sector=s,method='tglc',gaia=g,offset_arcsec=offset,flux='cal_psf_flux',raw='cal_aper_flux',url=url,sha256=fallback.digest(b),extracted_sha=fallback.digest(tmp.getvalue()),bytes=len(b),n=len(good),quality_zero=int(good.sum()),cadence=float(np.nanmedian(np.diff(t0))))
   dest.with_suffix('.json').write_text(json.dumps(m,indent=1));dest.with_suffix('.part').write_bytes(tmp.getvalue());dest.with_suffix('.part').replace(dest)
   return 'ok'
 except Exception as err:print('failed',t,s,type(err).__name__,str(err)[:65],flush=True);return 'failed'
def get():
 a=plan();cnt=collections.Counter()
 with ThreadPoolExecutor(2)as pool:
  for z in pool.map(getone,a):
   cnt[z]+=1
   if sum(cnt.values())%50==0:print(cnt,fallback.utc(),flush=True)
 print('done',cnt,fallback.utc(),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='get':get()
 else:plan()
