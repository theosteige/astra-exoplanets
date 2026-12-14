"""Exact sector allowlist and one pre-registered evaluation. No exploratory scoring."""
from score8 import *
import lock8
import argparse,io,os,time,zipfile,requests,warnings,shutil
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import constants,units
from astropy.io import fits
from astropy.utils import iers
iers.conf.auto_download=False
def save(path,x):
 assert not path.exists()
 tmp=path.with_name(path.name+'.part')
 with tmp.open('xb')as f:f.write(x)
 tmp.replace(path)
def record(path,data):save(path,(json.dumps(data,indent=1,allow_nan=False)+'\n').encode())
def pack(native):
 b=io.BytesIO();np.savez_compressed(b,**native);return b.getvalue()
def geo(u,stars):
 landing=load(F/'lock.json');assert u in landing['visits']and landing['star']==stars
 return landing
def identity():
 h=lock8.verify_lock();a=load(F/'release.json')
 assert __debug__ and re.fullmatch('[a-f0-9]{40}',a['remote']) and a['sha256']==h
 assert load(F/'lock.json')['utc'] < a['utc'] < stamp()
 return a
def decode(raw,star,u):
 with zipfile.ZipFile(io.BytesIO(raw))as z:
  assert len(z.namelist())==1;name=z.namelist()[0];info=z.getinfo(name)
  assert info.file_size<100*2**20 and name.lower().endswith('.fits')
  content=z.read(name)
 with warnings.catch_warnings(),fits.open(io.BytesIO(content),memmap=False)as f:
  warnings.simplefilter('ignore')
  p=f[0].header;h=f[1].header;a=f[1].data;s=int(u['sec'])
  assert int(p['SECTOR'])==s and int(p['CAMERA'])==int(u['cam']) and int(p['CCD'])==int(u['ccd'])
  assert int(h['BJDREFI'])==2457000 and h['TIMESYS']=='TDB'and h['TIMEPIXR']==.5
  t=a['TIME'].astype('d');corr=a['TIMECORR'].astype('d');tm=t-corr
  ym=2000.+(np.nanmedian(t)+2457000.-2451545.)/365.25
  dec=float(star['dec'])+(ym-2016.)*float(star['pmdec'])/3.6e6
  ra=float(star['ra'])+(ym-2016.)*float(star['pmra'])/(3.6e6*np.cos(np.deg2rad(dec)))
  x,y=WCS(f[2].header,naxis=2).world_to_pixel_values(ra,dec)
  x,y=float(x),float(y);assert 1.9<=x<=6.1 and 1.9<=y<=6.1
  hi,lo=np.nanmax(t),np.nanmin(t);assert 1900<lo<hi<4350 and 5<hi-lo<65
  grid=np.arange(np.nanmin(tm)-1,np.nanmax(tm)+1,.10)
  earth=get_body_barycentric('earth',Time(grid+2457000.,format='jd',scale='tdb')).xyz
  l,d=np.deg2rad([ra,dec]);dir=np.array([np.cos(l)*np.cos(d),np.sin(l)*np.cos(d),np.sin(d)])
  delay=dir@((earth/constants.c).to_value(units.day))
  times=tm+np.interp(tm,grid,delay)
  fl=a['FLUX'].astype('<f4');quality=a['QUALITY'].astype('<i4');dt=float(h['TIMEDEL'])
  assert fl.shape==(len(t),9,9) and abs(dt*86400.-(600. if s==28 else 200.))<.15
  measured=sha(fl.tobytes()+quality.tobytes()+t.tobytes()+corr.tobytes())
  native=dict(time=times,x=x,y=y,flux=fl,quality=quality,dt=dt)
  rec=dict(member=name,fits_sha256=sha(content),measurement_sha256=measured,rows=len(t),dt=dt,start=float(lo),end=float(hi),pm_ra=ra,pm_dec=dec,x=x,y=y,median_change_sec=float(np.nanmedian(times-t)*86400.))
  return native,rec
def pull(star,u,auth,out):
 sec=u['sec'];p=out/(str(sec)+'.json');z=p.with_suffix('.npz')
 assert geo(u,star)['star']==star and identity()==auth
 if p.exists():
  r=load(p);assert r['release']==auth and r['visit']==u and r['native']==digest(z)
  return r
 assert not z.exists()and not(out/(str(sec)+'.failed.json')).exists()and shutil.disk_usage(out).free>12.*2**30
 logs=[];r=dict(release=auth,visit=u,attempts=logs)
 try:
  for k in range(3):
   req=dict(utc=stamp(),url=u['url']);logs.append(req)
   assert req['utc']>auth['utc']
   try:
    with requests.get(u['url'],stream=True,timeout=(22,180),headers={'User-Agent':'NGTS-fixed-forecast/1.0'})as a:
     req.update(http=a.status_code,ctype=a.headers.get('Content-Type'));a.raise_for_status()
     b=io.BytesIO()
     for part in a.iter_content(2**17):
      b.write(part);assert b.tell()<=96*2**20
     data=b.getvalue()
     req.update(received=stamp(),nbytes=len(data),sha256=sha(data));break
   except requests.RequestException as e:
    req['connection_issue']=str(e)[:200]
    if k==2:raise
    time.sleep(3*2**k)
  native,rec=decode(data,star,u);buf=pack(native)
  r.update(meta=rec,native=sha(buf),finish=stamp())
  save(z,buf);record(p,r)
  print('Verified input',sec,r['meta']['rows'],flush=True);return r
 except Exception as e:
  r.update(error=repr(e)[:260]);record(out/(str(sec)+'.failed.json'),r);raise
def reduce(settings,auth,base):
 all_lc={};info=[];st=settings['star']
 for u in settings['visits']:
  sec=int(u['sec']);q=base/f'{sec}.json';r=load(q)
  assert r['native']==digest(q.with_suffix('.npz')) and r['release']==auth and r['visit']==u
  assert r['attempts'][0]['utc']>auth['utc']
  with np.load(q.with_suffix('.npz'),allow_pickle=False)as f:arr={k:f[k]for k in f.files}
  a={}
  for name in ['gaussian','aperture']:
   data,rec=pixel(arr,name);a[name]=rec
   all_lc[name+str(sec)]=np.vstack((data[0],data[1],np.full(len(data[0]),data[2]),np.full(len(data[0]),data[3])))
  info.append(dict(sec=sec,photometry=a,raw=r['meta']['measurement_sha256']))
 return info,all_lc
def summarize(lc):
 assert set(lc)=={k+str(s)for s in lock8.SECTIONS for k in ['gaussian','aperture']}
 def view(tag):
  output={}
  for sec in lock8.SECTIONS:
   x=lc[tag+str(sec)];assert len(x)==4
   output[sec]=(x[0],x[1],float(x[2,0]),float(x[3,0]))
  return output
 a,b=families();gauss=view('gaussian')
 primary=evaluate(gauss,a,1);mirror=evaluate(gauss,b,-1);ap=paired(view('aperture'),a,primary['index'])
 passed=bool(primary['first_gate']and not mirror['first_gate']and ap['z']>=3.)
 return dict(primary=primary,mirror=mirror,aperture=ap,pass_all=passed)
def main():
 parser=argparse.ArgumentParser();parser.add_argument('--release',required=True);parser.add_argument('--out',type=Path,default=D/'test8')
 p=parser.parse_args();auth=identity();assert p.release==auth['remote']
 spec=load(F/'lock.json');p.out.mkdir(parents=True,exist_ok=True)
 native=p.out/'native';native.mkdir(exist_ok=True)
 for visit in spec['visits']:pull(spec['star'],visit,auth,native)
 info,lc=reduce(spec,auth,native)
 buf=pack(lc);out=p.out/'visits.npz'
 if out.exists():assert digest(out)==sha(buf)
 else:save(out,buf)
 a=summarize(lc);result=dict(sha=sha(buf),release=auth,info=info,**a)
 record(p.out/'result.json',result)
 print('Registered',a['pass_all'],a['primary']['score'],a['primary']['null_p'],a['mirror']['score'],a['aperture']['z'])
if __name__=='__main__':main()
