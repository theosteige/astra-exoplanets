"""Acquire only released KBonus-BKG/APEXBA discovery tables. Record every accepted interval."""
from ranges import *
from collections import defaultdict
import argparse
RELEASE='cdf6a1c1bdd9af2ce92d156f6874bb6c369450ad'
BASE=D
def allocation():
 r,roles=tables();files=defaultdict(list)
 for v in roles:
  if v['role']!='train':continue
  k=int(v['KIC']);q=int(v['quarter'])
  assert q in map(int,r[k]['train'].split())and q not in map(int,r[k]['test'].split())
  files[k].append(v)
 for i,v in enumerate(r.values(),1):v['index']=i
 return r,files
def lc(src,ap,raw,data):
 k=int(src['KIC']);q=int(src['quarter']);h=fits.Header.fromstring(raw,sep='');assert explicit(h,src,ap)==q
 a=read_hdu(raw,data)
 t=a['TIME'].astype('<f8');p=a['FLUX'].astype('<f4')
 x=lambda name:a[name].astype('<f4')
 s=x('FLUX3'if ap else'SAP_FLUX');v=x('FLUX6'if ap else'PSF_FLUX_NOVA')
 ok=(a['SAP_QUALITY']==0)&np.isfinite(t)&np.isfinite(p)
 # Extended apertures have field-wide cosmic flags on most cadences.
 # Retain aperture/collateral cosmic flags only, remove every other bit.
 if ap:ok&=(a['QUALITY'].astype(np.int64)&~(128|8192))==0
 if np.any((t[ok]<0)|(t[ok]>1700))or np.any(np.diff(t[ok])<=0.):raise ValueError('time range/order')
 if np.any(np.diff(a['CADENCENO'][ok])<=0):raise ValueError('cadence order')
 if len(t)>5400:raise ValueError('unexpected table length')
 fields=dict(t=t,p=p,s=s,v=v,c=a['CADENCENO'].astype('<i4'))
 if ap:fields.update(a=x('FLUX1'),b=x('FLUX7'))
 else:fields.update(x=x('CENTROID_COLUMN'),y=x('CENTROID_ROW'),r=x('RED_CHI2'),b=x('SAP_BKG'))
 info=dict(kic=k,q=q,rows=len(t),selected=int(ok.sum()),header_sha256=sha(raw),sha256=sha(data),bytes=len(data),key=src['key'],CHANNEL=h.get('CHANNEL'),CROWDSAP=h.get('CROWDSAP'),TSTART=float(min(t[ok]))if ok.any()else None,TSTOP=float(max(t[ok]))if ok.any()else None)
 return info,{f:v[ok]for f,v in fields.items()}
def one(k,star,files,release,disk):
 assert __debug__ and RELEASE and release==RELEASE and shutil.disk_usage(D).free>13.25*1024**3
 product=disk/f'{k}.npz';receipt=disk/f'{k}.json'
 if receipt.exists():
  assert digest(product)==load(receipt)['product'];return True
 assert not product.exists()
 rows=defaultdict(list);ap=star['survey']=='apex'
 for v in files:
  assert v['role']=='train'and int(v['KIC'])==k and int(v['quarter']) in map(int,star['train'].split())
  rows[v['key']].append(v)
 log=[];index={};units=[];src=[];when=stamp()
 try:
  for name,group in rows.items():
   off,ix=inspect(group,ap,log);index[name]=ix
   for x in group:
    q=int(x['quarter']);hdr,lo,end=off[q]
    body=getbytes(x,lo,end-1,log,'Quarter',q)
    rec,fields=lc(x,ap,hdr,body)
    rec.update(lo=lo,hi=end-1)
    src.append(rec);units.append(fields)
  assert [x['q']for x in src]==list(map(int,star['train'].split()))
  out={f:np.concatenate([u[f]for u in units])for f in units[0]}
  assert np.all(np.diff(out['t'])>0)
  a=io.BytesIO();np.savez_compressed(a,**out);buf=a.getvalue()
  record=dict(KIC=k,allocation=H,release=release,start=when,finish=stamp(),product=sha(buf),array_sha256=sha(b''.join(out[f].tobytes()for f in sorted(out))),sources=src,headers=index,requests=log)
  atomic(product,buf);atomic(receipt,(json.dumps(record,indent=1)+'\n').encode())
  print('OK',k,len(src),len(log),len(out['t']),len(buf),flush=True)
  return True
 except Exception as e:
  fail=disk/'attempts';fail.mkdir(exist_ok=True)
  atomic(fail/f'{k}_{time.time_ns()}.json',(json.dumps(dict(KIC=k,allocation=H,release=release,when=when,finish=stamp(),log=log,headers=index,reason=repr(e)),indent=1)+'\n').encode())
  print('FAIL',k,type(e).__name__,str(e)[:320],flush=True)
  return False
def main(args):
 assert RELEASE and args.release==RELEASE and 1<=args.workers<=3
 r,f=allocation()
 args.dest.mkdir(parents=True,exist_ok=True)
 keys=[int(s)for s in args.targets.split(',')]if args.targets else list(r)
 assert len(set(keys))==len(keys) and set(keys)<=set(r)
 print('Start',stamp(),H,args.release,len(keys),flush=True)
 with ThreadPoolExecutor(args.workers)as pool:ok=list(pool.map(lambda k:one(k,r[k],f[k],args.release,args.dest),keys))
 print('Done',stamp(),sum(ok),len(keys),flush=True)
 if not all(ok):raise RuntimeError('incomplete acquisition')
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--release',required=True);p.add_argument('--targets');p.add_argument('--workers',type=int,default=2);p.add_argument('--dest',type=Path,default=D/'derived')
 main(p.parse_args())
def loaded(k,disk=None):
 disk=BASE/'derived'if disk is None else disk
 rec=load(disk/f'{k}.json');path=disk/f'{k}.npz'
 assert rec['allocation']==H and rec['KIC']==k and digest(path)==rec['product']
 with np.load(path,allow_pickle=False)as f:data={n:f[n]for n in f.files}
 assert sha(b''.join(data[n].tobytes()for n in sorted(data)))==rec['array_sha256']
 n=0
 for v in rec['sources']:
  b=n+v['selected'];y={u:q[n:b].astype(float)for u,q in data.items()};n=b
  if not len(y['t']):continue
  # The alternate extraction is on the same exposures. Prefer a mean PSF
  # estimate if background SAP is mostly missing or has negative baseline.
  alt='s' if np.sum(np.isfinite(y['s']))>.9*len(y['s'])and np.nanmedian(y['s'])>0 else 'v'
  cap=dict(v,alternate=alt)
  mask=np.isfinite(y[alt])
  yield cap,y['t'][mask],y[alt][mask],y['p'][mask]
 assert n==len(data['t'])
