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
 if not r['control']:return None
 v=next(u for u in rows(BASE/'controls.csv')if int(u['kepid'])==k and u['kepler_name']==r['control'])
 return dict(P=float(v['koi_period']),E=float(v['koi_time0bk']),d=float(v['koi_duration'])/24.,sign=1,A=0.,B=0.,j=0,k=0,inner=0.)
def inspect(k,r,root,injection=None,swap=False):
 title='swap'if swap else ('scan'if not injection else ('positive'if injection[1]==1 else 'negative'))
 direction=root/title;direction.mkdir(exist_ok=True)
 path=direction/f'{k}.json';origin=load(root/'derived'/f'{k}.json')
 if path.is_file():
  s=load(path);assert s['allocation']==H and s['arrays']==origin['array_sha256'];return
 known=fixed(k,r);reference=injection[0]if injection else known
 now=time.process_time()
 data=prepare(k,root/'derived',injection=injection,unmask=r['control']or False)
 assert len(data)>=2
 if swap:
  turns={int(q)for q in swap};assert turns.issubset({s[0]['q'] for s in data})
  data=[tuple(s[:-1])+((-1. if s[0]['q'] in turns else 1.)*s[-1],)for s in data]
 raw,checks,total=discover(data,r)
 state=dict(swap=swap,KIC=k,allocation=H,arrays=origin['array_sha256'],control=r['control'],injection_sign=(injection[1]if injection else None),span=float(data[-1][1][-1]-data[0][1][0]),trials=total,grids=checks)
 for sign,key in [(1,'dip'),(-1,'bright')]:
  for mode,group in raw.items():
   code=mode+'_'+key;state[code]=ranked(group,sign,limit=16)
   if reference:state['rank_'+code]=match(reference,state[code])
 if reference:state['truth']=reference
 atomic(path,(json.dumps(state,indent=1,allow_nan=False)+'\n').encode())
 best=lambda key:round(state[key][0]['rank'],2)if state[key]else 0.
 print(title,r['index'],k,'CPU',round(time.process_time()-now,2),'linear',best('linear_dip'),best('linear_bright'),'smooth',best('smooth_dip'),best('smooth_bright'),'ranks',*[v for f,v in state.items()if f.startswith('rank_')],flush=True)
def run(args):
 rv=allocation()[0];inj=load(BASE/'injection_plan.json')
 plans={int(row['KIC']):row for row in inj['plans']};swaps=inj['swaps']
 for k,r in rv.items():
  if not args.start<=int(r['index'])<=args.end:continue
  if args.available and not (args.root/'derived'/f'{k}.json').exists():continue
  if args.command=='search':inspect(k,r,args.root)
  if args.command=='inject'and k in plans:
   for sign in [1,-1]:inspect(k,r,args.root,injection=(plans[k],sign))
  if args.command=='swap' and str(k)in swaps:inspect(k,r,args.root,swap=swaps[str(k)])
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('command',choices=['search','inject','swap'])
 p.add_argument('--root',type=Path,default=BASE)
 p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=9999)
 p.add_argument('--available',action='store_true')
 run(p.parse_args())
