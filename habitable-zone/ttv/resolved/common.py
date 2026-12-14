"""Compare fitted discovery epochs only against other independently assigned discovery apertures."""
from evidence import *
from family import stars
def compare(root):
 records=[]
 for k,cases in stars():
  meta=load(root/f'derived/{k}.json')
  for c in cases:
   if c["choice"]<=0:continue
   p,e,d=c['prediction']['nominal']
   for h in c['prediction']['events']:
    z=next(z for z in meta['sources']if z['q']==h['q'])
    records.append(dict(KIC=k,choice=c['choice'],q=h['q'],n=h['n'],t=e+p*h['n'],d=d,channel=z['CHANNEL'],module=z['MODULE'],others=[]))
 for k,v in allocation()[0].items():
  data=prepare(k,root/'derived')
  for r in records:
   if k==r['KIC']:continue
   t0=r['t'];d=r['d'];rad=max(3.2*d,6.2*LC)
   for m,t,y,s,err,*_ in data:
    if m['q']!=r['q']or not t[0]<t0<t[-1]:continue
    a,b=np.searchsorted(t,[t0-rad,t0+rad]);x=(t[a:b]-t0)/d
    if len(x)<9 or np.sum(x<-.7)<2 or np.sum(x>.7)<2:continue
    model=shape(x*d,d)
    if np.sum(model)<.48*d/LC:continue
    est=estimate_at(x,y[a:b],model,err)
    if est is None:continue
    r['others'].append(dict(KIC=k,z=est[0]/est[1],module=m['MODULE'],channel=m['CHANNEL']))
 for r in records:
  hits=r['others'];x=np.asarray([u['z']for u in hits])
  focal=[u for u in hits if u['module']==r['module']]
  r.update(N=len(x),median=float(np.median(x))if len(x)else None,strong=sum(1 for t in x if t>3.5),bright=sum(1 for t in x if t< -3.5),focal=len(focal),same_channel=sum(u['channel']==r['channel']for u in hits))
  print(r['KIC'],r['choice'],r['q'],r['n'],r['N'],round(r['median']or 0.,3),r['strong'],r['bright'],r['focal'],r['same_channel'])
 (root/'common.json').write_text(json.dumps(records,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':compare(Path(os.environ.get('SHORT_ROOT',str(BASE))))
