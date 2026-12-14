"""Contemporaneous mission pipeline checks on 44 discovery-only comparison stars."""
from single588_challenge import *
from acquire import LOCK
from concurrent.futures import ThreadPoolExecutor
import csv
FIXED='f280756acd9698cd6da45569dee2e70da8d07717f91ed012c9c1e3bf00950cf5'
@lru_cache()
def members():
 f=F/'controls.csv';assert sha(f.read_bytes())==FIXED
 v={int(r['epic']):r for r in csv.DictReader(f.open())}
 for e in v:
  r=sample()[e];assert C in r.train and C not in r.test and e not in (E,212563850,212563954)
 return v
def source_c6(e):
 if e not in members():raise ValueError('not in comparison roster')
 u=address(e,6,'mast')
 p=A/'isolated'/f'control_{e}_6.npz';g=p.with_suffix('.json')
 if g.is_file():
  m=json.loads(g.read_bytes())
  if m['url']!=u or m['split']!=LOCK or m['selection']!=FIXED or sha(p.read_bytes())!=m['npz']:raise ValueError('corrupt cache')
 else:
  with session().get(u,timeout=(12,60))as z:
   z.raise_for_status();b=z.content
  with fits.open(io.BytesIO(b),memmap=False)as h:
   a,d=h[0].header,h[1].header
   if int(a['KEPLERID'])!=e or int(a['CAMPAIGN'])!=6 or d['TIMESYS']!='TDB'or d['BJDREFI']!=2454833:raise ValueError('source')
   x=io.BytesIO();np.savez_compressed(x,**{k:h[1].data[k]for k in ['TIME','SAP_FLUX','PDCSAP_FLUX','POS_CORR1','POS_CORR2','SAP_QUALITY','CADENCENO']})
   m=dict(epic=e,campaign=6,url=u,sha256=sha(b),size=len(b),npz=sha(x.getvalue()),channel=int(a['CHANNEL']),split=LOCK,selection=FIXED,utc=stamp())
   write(p,x.getvalue());write(g,(json.dumps(m)+'\n').encode())
 with np.load(p,allow_pickle=False)as a:return dict(a),m
def run():
 rows=[];meta=[]
 with ThreadPoolExecutor(max_workers=2)as pool:
  for d,r in pool.map(source_c6,members()):
   e=r['epic'];row=members()[e]
   t,f,y,x,u,flags,cad=[d[k].astype(float)for k in ['TIME','SAP_FLUX','PDCSAP_FLUX','POS_CORR1','POS_CORR2','SAP_QUALITY','CADENCENO']]
   frameq=lambda n:int(flags[cad==n][0])if np.any(cad==n)else -1
   info={k:r[k]for k in ('epic','campaign','url','sha256','size','channel')}
   meta.append(dict(**info,anomaly_flag=frameq(112673),q674=frameq(112674),q675=frameq(112675),q676=frameq(112676),q677=frameq(112677),q679=frameq(112679)))
   k=np.isfinite(t+f+x+u)&(f>0)&((flags.astype(int)&1130799)==0)
   if k.sum()<450:continue
   z,l=local(t[k],f[k],x[k],u[k],days=.28,scale=.085,span=20.,neighbors=64)
   j=np.isfinite(t+y)&(y>0)&(flags==0)
   h=(flags[k]==0)&(l<.25)
   for tag,time,flux in [('SAP',t[k][h],z[h]),('PDC',t[j],1.e6*(y[j]/np.median(y[j])-1.))]:
    v=event(time,flux)
    if v:rows.append(dict(epic=e,source=tag,channel=r['channel'],sff_z=row['z'],sff_depth=row['depth'],**v))
   print('Processed',e,r['channel'],len(rows),flush=True)
 save(F/'detector.csv',rows);save(F/'detector_inputs.csv',meta)
 for tag in ['SAP','PDC']:
  x=np.array([[r[k]for k in ('z','depth','chi')]for r in rows if r['source']==tag and r['channel']==77])
  print(tag,len(x),'median',np.median(x,axis=0),'z extrema',x[:,0].min(),x[:,0].max(),flush=True)
if __name__=='__main__':run()
