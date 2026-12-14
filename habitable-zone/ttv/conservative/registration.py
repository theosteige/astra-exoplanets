"""Build conditional forecasts from the signed D arrays. Never read a test file."""
from adaptive import *
from freeze import CTRL,sha,save,read
from control_scope import validate
import family
from pathlib import Path
def run(root,dest):
 dest.mkdir(exist_ok=True)
 r=allocation()[0]; x=load(root/'adaptive.json')['clocks']
 ctrl=validate(root)['control'];anchors=read(root/'control_planets.csv')
 first=np.load(root/'shift_forecasts.npz',allow_pickle=False)
 alldraws=np.frombuffer((root/'adaptive_draws.f64').read_bytes(),dtype='<f8').reshape(len(x),2048,6)
 out=[];allpost=[]
 for item,draw in zip(x,alldraws):
  k=item['KIC'];key=item['key'];u=item['clock'];assert r[k]['science']=='1'
  other=first[key];windows0=windows(r[k],u,draw)[0]
  assert windows0==item['estimate']['slots'] and item['id']==len(out)
  out.append(dict(item,kind='science',prior=r[k]['test'],known=None))
  allpost.append(np.stack([draw,other]))
 first.close()
 for k0 in sorted(ctrl,key=int):
  k=int(k0);key=k0+'_linear_dip_control';q0=ctrl[k0];label=q0['name']
  prior=' '.join(map(str,q0['H']))
  s=load(root/f'scan/{k}.json');assert s['allocation']==H
  u=dict(s['linear_dip'][0],span=s['span']);data=prepare(k,root/'derived',unmask=label)
  draw,desc,ev=draw_local(data,u,key)
  alt,initial,_,_=uncertainty(data,u,key,pow2=15)
  z=estimate(dict(r[k],test=prior),u,draw,ev,key)
  a=next(v for v in anchors if v['kepler_name']==label and v['kepid']==k0)
  match=bool(s.get('rank_linear_dip')==1 and abs(u['P']/float(a['koi_period'])-1)<.001)
  out.append(dict(id=len(out),key=key,KIC=k,clock=u,local=desc,estimate=z,kind='retrospective',prior=prior,known=a,identified=match,first=initial))
  print(k,label,len(z['slots']),z.get('fixed'),round(desc['history'][-1]['ess'],1),flush=True)
  allpost.append(np.stack([draw,alt]))
 assert len(out)==len(x)+3 and all(q['clock']['sign']==1 for q in out[-3:])
 data=np.asarray(allpost,dtype='<f8');assert data.shape==(len(out),2,2048,6)
 assert np.isfinite(data).all()and np.min(data[:,:,:,5])>0.
 with (dest/'draws.f64').open('xb')as g:g.write(data.tobytes())
 files=[z for z in read(root/'roles.csv.gz') if z['role']=='test' and int(z['KIC']) in {u['KIC']for u in x}]
 assert all(not f['seen_sha']for f in files) and len(files)==sum(len(v['test'].split())for k,v in r.items()if k in {u['KIC']for u in x})
 save(dest/'predictions.json',dict(allocation=H,family=family.spec(root,len(out)),labels=COLUMNS,shape=data.shape,sha256=sha(data.tobytes()),clocks=out,science_files=files,disclosure='All D survivors and three previously used calibration hosts fixed before science H. D-conditioned local models only. No global period claims.'))
if __name__=='__main__':run(BASE,BASE/'forecast')
