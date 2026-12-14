"""Finite-exposure injection sensitivity in discovery data only."""
from detect import *
def random_unit(*keys):
 return int(sha(repr(('KIC2166',*keys)).encode())[:13],16)/16**13
def protocol(rows):
 plans=[]
 for typ in ['cool','extension']:
  s=sorted((v for v in rows.values()if v['category']==typ),key=lambda v:float(v['det16']))
  # Sample 18 stars in S/N order. Each radius occurs once per sextile.
  for block in range(6):
   for j,rad in enumerate([1.,1.6,2.5]):
    index=int((block*3+(j+block)%3+.5)*len(s)/18)
    v=s[index];k=int(v['KIC']);r=float(v['R']);m=float(v['M']);p0=float(v['rg'])
    p=p0*(.86+.91*random_unit(k,0));e=855.+p*(random_unit(k,1)-.5)
    b=.12+.68*random_unit(k,2);d=1.8149*r*(p/m)**(1/3)*np.sqrt(1.-b*b)/24.
    sign=1 if (block+j)%2==0 else -1
    depth=1e6*(rad/(109.076*r))**2
    nominal=float(v['det16'])*(rad/1.6)**2*np.sqrt(p0/p)*(d*24./float(v['duration']))**.30
    plans.append(dict(KIC=k,category=typ,block=block,rad=rad,P=p,E=e,d=d,b=b,depth=depth,sign=sign,nominal=nominal))
 assert len(plans)==len(set(v['KIC']for v in plans))==36
 return plans
def make():
 r,_=allocation()
 p=protocol(r)
 plan=dict(allocation=H,description='Discovery photometry, 18 stars per temperature group. Positive and negative injections. Report ranks, timing residuals, aliases and misses. No independent verification.',script=digest(Path(__file__)),detector={n:digest(BASE/n)for n in ('filtering.py','pairs.c','detect.py')},plans=p)
 dest=BASE/'injection_plan.json'
 atomic(dest,(json.dumps(plan,indent=1)+'\n').encode());print('Injection plan',digest(dest))
def check_hit(p,e,d,span,trials):
 match=None;alias=None
 for i,v in enumerate(trials):
  if abs(v['P']/p-1.)<max(.001,.5*d/span)and abs(residual(v['E'],p,e))<d:
   match=dict(choice=i+1,z=v['rank'],period=v['P'],epoch=v['E'],drift=float((v['P']/p-1)*span/d));break
  if alias is None and any(abs(v['P']/p-q)<q*.001 for q in [.25,1/3,.5,2/3,1.5,2,3,4]):alias=i+1
 return match,alias
def run(folder,disk=None):
 rows,_=allocation()
 digest_plan=digest(BASE/'injection_plan.json');o=load(BASE/'injection_plan.json')
 assert o['allocation']==H and o['plans']==protocol(rows)and o['script']==digest(Path(__file__))
 for n,h in o['detector'].items():assert digest(BASE/n)==h,n
 folder.mkdir(parents=True,exist_ok=True)
 for plan in o['plans']:
  k=plan['KIC'];r=rows[k];p,e,d=[plan[u]for u in ('P','E','d')]
  dest=folder/f'{k}.json'
  if dest.exists():continue
  sign=plan['sign'];trial=detect(r,disk,injection=(p,e,d,sign*plan['depth']))
  seq=trial['dip'if sign>0 else'bright']
  match,alias=check_hit(p,e,d,trial['span'],seq)
  result=dict(plan=digest_plan,KIC=k,sign=sign,rank1=(seq or [None])[0],match=match,alias=alias)
  atomic(dest,(json.dumps(result,indent=1,allow_nan=False)+'\n').encode())
  print(k,plan['rad'],sign,round(plan['nominal'],2),match and match['choice'],alias,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--plan',action='store_true');p.add_argument('--folder',type=Path,default=BASE/'injected');p.add_argument('--disk',type=Path)
 a=p.parse_args();make()if a.plan else run(a.folder,a.disk)
