"""Search all previously spent discovery visits, both signs, with separate linear and timing-offset families."""
from discovery import allocation,H,load,digest,atomic,BASE,utc
from filtering import prepare,maps,shape
from engine import *
from design import rows
import sys,argparse,time,json,tempfile,gzip
def match(m,ranked):
 a=centers(m)
 for index,v in enumerate(ranked):
  if abs(v['P']/m['P']-1.)>.01:continue
  b=centers(v)
  if len(b)==0:continue
  diff=np.min(abs(a[:,None]-b),axis=1)
  if np.mean(diff<.50*m['d'])>=.65:return index+1
 return None
def fixed(k,r):
 if int(r['science']):return None
 v=next(u for u in rows(BASE/'controls.csv')if int(u['kepid'])==k and u['kepler_name']==r['control'])
 return dict(P=float(v['koi_period']),E=float(v['koi_time0bk']),d=float(v['koi_duration'])/24.,sign=1,A=0.,B=0.,j=0,k=0,inner=0.)
def inspect(k,r,root,injection=None,null=None):
 title='scan'if not injection else (('positive'if injection[1]==1 else 'negative')+str(round(10.*injection[0]['Rp'])))
 if null is not None:
  assert k==5080636 and not injection and 0<=null<12
  title=f'null{null:02d}'
 direction=root/title;direction.mkdir(exist_ok=True)
 path=direction/f'{k}.json';origin=load(root/'derived'/f'{k}.json')
 if path.is_file():
  s=load(path);assert s['allocation']==H and s['arrays']==origin['array_sha256'];return
 known=fixed(k,r);reference=injection[0]if injection else known
 now=time.process_time()
 data=prepare(k,root/'derived',injection=injection,unmask=r['control']or False,null=null)
 assert len(data)>=2
 total={};raw={'linear':[],'offset':[],'smooth':[]};checks=[]
 for h,a,b in bands(r):
  i0,z,w=maps(data,h/24.)
  if np.all(w==0.)and np.all(z==0.):
   print('empty map',k,h,a,b,'no trial for this band',flush=True)
   continue
  assert np.isfinite(z).all()and np.isfinite(w).all()and np.any(w>0.)
  for j,m,pin,lo,hi,bins in intervals(r,a,b):
   count,peaks=one(z,w,lo,hi,h,j,m,pin,bins)
   t='offset'if j else 'smooth'if m else 'linear'
   total[t]=total.get(t,0)+count
   raw[t].extend(decode(y,i0,len(z),h)for y in peaks)
   checks.append(dict(h=h,j=j,k=m,anchor=pin,lo=lo,hi=hi,count=count,peaks=len(peaks)))
 state=dict(KIC=k,null=null,allocation=H,arrays=origin['array_sha256'],control=r['control'],injection_sign=(injection[1]if injection else None),span=float(data[-1][1][-1]-data[0][1][0]),trials=total,grids=checks)
 for sign,key in [(1,'dip'),(-1,'bright')]:
  for mode,group in raw.items():
   code=mode+'_'+key;state[code]=ranked(group,sign,limit=16)
   if reference:state['rank_'+code]=match(reference,state[code])
 if reference:state['truth']=reference
 atomic(path,(json.dumps(state,indent=1,allow_nan=False)+'\n').encode())
 best=lambda key:round(state[key][0]['rank'],2)if state[key]else 0.
 print(title,r['index'],k,'CPU',round(time.process_time()-now,2),'linear',best('linear_dip'),best('linear_bright'),'offset',best('offset_dip'),best('offset_bright'),'smooth',best('smooth_dip'),best('smooth_bright'),'ranks',*[v for f,v in state.items()if f.startswith('rank_')],flush=True)
def run(args):
 rv=allocation()[0];inj=load(BASE/'injection_plan.json')['plans'];design={int(z['KIC']):[a for a in inj if z['KIC']==a['KIC']]for z in inj};root=args.root
 for k,r in rv.items():
  if not args.start<=int(r['index'])<=args.end:continue
  if args.command=='search':
   if args.available and not (root/'derived'/f'{k}.json').exists():continue
   inspect(k,r,root)
  elif k in design:
   for entry in design[k]:
    for x in [1,-1]:inspect(k,r,root,(entry,x))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('command',choices=['search','inject']);p.add_argument('--root',type=Path,default=BASE);p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=10);p.add_argument('--available',action='store_true')
 run(p.parse_args())
