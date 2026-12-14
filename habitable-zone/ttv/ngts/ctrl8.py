"""TOI-715 b calibration using only previous projects' already examined controls."""
from score8 import *
import io
G=5262666416118954368
def prior():
 old=D.parent.parent/'ffi';s=old/'predictions'/f'{G}.json';clock=load(s)
 assert clock['control']=='TOI-715 b'and clock['kind']=='known positive control'
 tglc=old/'train'/f'{G}.npz';meta=load(tglc.with_suffix('.json'))
 assert meta['source_id']==G and meta['extraction_sha256']==digest(tglc)
 data={};info={}
 with np.load(tglc,allow_pickle=False)as f:
  for key in f.files:
   sec=int(key)
   if sec<27:continue
   a=f[key];m=meta['sectors'][key];assert m['header']['SECTOR']==sec and m['header']['GAIADR3']==G
   keep=(a['f']==0)&np.isfinite(a['t'])&np.isfinite(a['a'])
   t=a['t'][keep].astype('d');fl=a['a'][keep].astype('d')
   if len(t)<48:continue
   p,stats=light(t,fl,600./86400.);info[key]=dict(type='TGLC',url=m['url'],sha256=m['sha256'],stats=stats)
   data[key]=np.vstack((p[0],p[1],np.full(len(t),p[2]),np.full(len(t),p[3])))
 for sec in (97,98):
  p=old/'heldout'/f'{G}_s{sec:03d}.npz';m=load(p.with_suffix('.json'))
  assert m['source_id']==G and m['sec']==sec and digest(p)==m['extracted_sha256']
  with np.load(p,allow_pickle=False)as f:h={k:f[k]for k in f.files}
  h['time']=h.pop('t');v,stats=pixel(h,'gaussian')
  data[str(sec)]=np.vstack((v[0],v[1],np.full(len(v[0]),v[2]),np.full(len(v[0]),v[3])))
  info[str(sec)]=dict(type='TESSCut',url=m['url'],sha256=m['fits_sha256'],native=m['extracted_sha256'],stats=stats)
 q=dict(name=clock['control'],tic=clock['tic'],g=G,P=clock['period_days'],E=clock['t0_btjd'],h=clock['duration_hours'],forecast_sha=digest(s),tglc_archive_sha=meta['extraction_sha256'],receipts=info)
 return q,data
def load_cache():
 m=load(F/'positive.json')
 assert digest(F/'positive.npz')==m['product']
 with np.load(F/'positive.npz',allow_pickle=False)as f:data={int(k):f[k]for k in f.files}
 return m,{k:(x[0],x[1],float(x[2,0]),float(x[3,0]))for k,x in data.items()}
def clocks(m):
 # Rescale the tested target's full dispersion in units of duration at
 # the last possible observation. Center this *retrospective* control on
 # the previously published discovery-only direct forecast.
 a=families()[0].copy();proposal=load(F/'posterior.json')[0]['info']
 k1=(4250.-proposal['mean']['E'])/proposal['mean']['P'];k2=(3990.-m['E'])/m['P']
 a[:,0]=m['P']+(a[:,0]-proposal['mean']['P'])*(k1/k2)*m['h']/.78
 a[:,1]=m['E']+(a[:,1]-proposal['mean']['E'])*m['h']/.78
 a[:,2]=a[:,2]*m['h']/.78
 return a
def trial():
 m,v=load_cache();p=clocks(m)
 result=evaluate(v,p,1);peak=result['model']
 ep=np.array([m['P'],m['E'],m['h']])
 exact=paired(v,ep[None,:],0)
 result['original_fixed']=exact;result['sectors_used']=sorted(v)
 result['offset_hours_last']=float((peak[1]-m['E']+(3990.-m['E'])/m['P']*(peak[0]-m['P']))*24.)
 print('TOI-715 b',len(v),result['score'],result['null_p'],result['offset_hours_last'],result['first_gate'],exact['z'],result['events'],flush=True)
 return result
if __name__=='__main__':
 if '--prepare'in sys.argv:
  m,v=prior();dst=F/'positive.npz';assert not dst.exists()
  np.savez_compressed(dst,**v);m['product']=digest(dst)
  (F/'positive.json').write_text(json.dumps(m,indent=1,allow_nan=False)+'\n')
 result=trial();out=F/'control.json'
 if out.exists():assert load(out)==result
 else:out.write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
