"""One prospective batch, fully determined by the remote split and remote forecast."""
from prospective import *
from freeze_test import verify_test
import argparse,io,time,zipfile,requests,warnings,shutil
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
def pack(arr):
 b=io.BytesIO();np.savez_compressed(b,series=arr);return b.getvalue()
def auth_check():
 h=verify_test();r=read(T/'release.json')
 assert __debug__ and re.fullmatch('[a-f0-9]{40}',r['remote'])and r['sha256']==h
 assert read(T/'lock.json')['utc']<r['utc']<stamp()
 return r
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
  hi,lo=np.nanmax(t),np.nanmin(t);assert 2300<lo<hi<4350 and 5<hi-lo<65
  grid=np.arange(np.nanmin(tm)-1,np.nanmax(tm)+1,.10)
  earth=get_body_barycentric('earth',Time(grid+2457000.,format='jd',scale='tdb')).xyz
  l,d=np.deg2rad([ra,dec]);dir=np.array([np.cos(l)*np.cos(d),np.sin(l)*np.cos(d),np.sin(d)])
  delay=dir@((earth/constants.c).to_value(units.day))
  times=tm+np.interp(tm,grid,delay)
  fl=a['FLUX'].astype('<f4');quality=a['QUALITY'].astype('<i4');dt=float(h['TIMEDEL'])
  assert fl.shape==(len(t),9,9) and abs(dt*86400.-(600. if s<=55 else 200.))<.15
  measured=sha(fl.tobytes()+quality.tobytes()+t.tobytes()+corr.tobytes())
  native=dict(time=times,x=x,y=y,flux=fl,quality=quality,dt=dt)
  rec=dict(member=name,fits_sha256=sha(content),measurement_sha256=measured,rows=len(t),dt=dt,start=float(lo),end=float(hi),pm_ra=ra,pm_dec=dec,x=x,y=y,median_change_sec=float(np.nanmedian(times-t)*86400.))
  return native,rec
def furnish(data,star,u):
 native,rec=decode(data,star,u);v=cut(native);dt=rec['dt']
 details={}
 for col in ['g','a']:
  _,details[col]=normalize(v['time'],v[col],dt)
 b=pack(v)
 rec['reduced_sha256']=sha(b);rec['cadence_sha256']=sha(v.tobytes())
 return rec,b,details
def from_archive(u,logs):
 for attempt in range(4):
  q=dict(request=stamp(),url=u['url']);logs.append(q)
  try:
   with requests.get(u['url'],stream=True,timeout=(20,170),headers={'User-Agent':'Registered-transit-recurrence/1.0'})as a:
    q.update(status=a.status_code,content_type=a.headers.get('Content-Type'));a.raise_for_status()
    b=io.BytesIO()
    for part in a.iter_content(2**17):
     b.write(part);assert b.tell()<=96*2**20
    data=b.getvalue();q.update(received=stamp(),nbytes=len(data),sha256=sha(data))
    if not zipfile.is_zipfile(io.BytesIO(data)):raise ValueError('invalid ZIP container')
    return data
  except (requests.RequestException,ValueError) as e:
   q['problem']=str(e)[:220]
   if attempt==3:raise
   time.sleep(3*2**attempt)
def existing(family,u,auth,out):
 star=family['star'];path=out/star['tic']/(u['sec']+'.json');reduced=path.with_suffix('.npz')
 x=read(path)
 assert x['visit']==u and x['auth']==auth and x['attempts'][0]['request']>auth['utc']
 if x['success']:
  assert digest(reduced)==x['meta']['reduced_sha256']
  with np.load(reduced,allow_pickle=False)as f:v=f['series']
  assert sha(v.tobytes())==x['meta']['cadence_sha256']
  dt=x['meta']['dt'];seq={}
  for k in ['g','a']:
   vals,details=normalize(v['time'],v[k],dt);assert details==x['statistics'][k];seq[k]=vals
  return seq
 assert not reduced.exists()and 'failure'in x
 return None
def retrieve(family,u,auth,out,check=False):
 # Only accept exact registered coordinates and sectors, even on a replay.
 assert digest(T/'lock.json')==auth['sha256']and read(T/'release.json')==auth
 assert family in read(T/'lock.json')['stars']and u in family['visits']and u['role']=='reserve'
 star=family['star'];path=out/star['tic']/(u['sec']+'.json');reduced=path.with_suffix('.npz')
 if check or path.exists():
  v=existing(family,u,auth,out)
  if check and v is not None:
   prior=read(path);logs=[];b=from_archive(u,logs);meta,q,stats=furnish(b,star,u)
   assert meta['measurement_sha256']==prior['meta']['measurement_sha256']
   assert meta['cadence_sha256']==prior['meta']['cadence_sha256']and digest(reduced)==sha(q)
   print('Identical measurement arrays',star['tic'],u['sec'],flush=True)
  return
 path.parent.mkdir(parents=True,exist_ok=True)
 assert shutil.disk_usage(out).free>10.*2**30,'disk floor'
 logs=[];r=dict(auth=auth,visit=u,attempts=logs,success=False)
 try:
  b=from_archive(u,logs);meta,buf,details=furnish(b,star,u)
 except (requests.RequestException,zipfile.BadZipFile,ValueError,AssertionError,OSError,KeyError)as fail:
  assert logs
  r.update(failure=repr(fail)[:240],finish=stamp())
  record(path,r);print('Unavailable or rejected by input checks',star['tic'],u['sec'],flush=True);return
 if reduced.exists():assert digest(reduced)==sha(buf)
 else:save(reduced,buf)
 r.update(success=True,meta=meta,statistics=details,finish=stamp())
 record(path,r);print('Measurement digest captured',star['tic'],u['sec'],len(buf),flush=True)
def outcomes(family,auth,out):
 tic=family['star']['tic'];g={};a={};missing=[]
 for u in family['visits']:
  v=existing(family,u,auth,out)
  if v is None:missing.append(int(u['sec']));continue
  g[int(u['sec'])]=v['g'];a[int(u['sec'])]=v['a']
 tested=[]
 for z in family['families']:
  models=np.asarray(z['models']);sg=z['sign']
  result=measure(g,a,models,sg,int(tic));tested.append(dict(index=z['index'],sign=sg,**result))
 mirror=tested[-1];assert mirror['sign']==-1
 passes=[u['index']for u in tested[:-1]if u['pass_gate'] and not mirror['pass_gate']]
 return dict(tic=tic,nvalid=len(g),missing=missing,results=tested,pass_indices=passes)
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=D/'reserve')
 group=p.add_mutually_exclusive_group(required=True)
 group.add_argument('--release');group.add_argument('--offline',action='store_true');group.add_argument('--verify-archive',action='store_true')
 args=p.parse_args();auth=auth_check();targets=read(T/'lock.json')['stars']
 if args.release:
  assert args.release==auth['remote']and args.out==D/'reserve'
 if args.verify_archive or args.release:
  for family in targets:
   for u in family['visits']:retrieve(family,u,auth,args.out,args.verify_archive)
 # All telemetry attempts must finish before any timing score is printed.
 assert all((args.out/f['star']['tic']/(v['sec']+'.json')).is_file()for f in targets for v in f['visits'])
 out=[outcomes(family,auth,args.out)for family in targets]
 dest=args.out/'outcomes.json'
 if args.offline or dest.exists():assert read(dest)==out
 else:record(dest,out)
 for t in out:
  print(t['tic'],t['nvalid'],t['missing'],t['pass_indices'],[(z['index'],z['sign'],round(z['main'].get('score',0.),3),z['main'].get('one_tail'),round(z['second'].get('z',0.),3))for z in t['results']],flush=True)
if __name__=='__main__':main()
