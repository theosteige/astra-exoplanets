"""Red-noise diagnostic under quarter sign randomization, retaining the entire map and masks."""
from scan import *
from design import save
def run(root,count=16):
 roster=allocation()[0];out=[]
 for k,r in roster.items():
  if not int(r['science']):continue
  data=prepare(k,root/'derived');assert len(data)>=6
  rng=np.random.default_rng(950173+k);n=len(data)
  # Distinct pairs modulo the global sign, with nearly equal numbers of plus and minus quarters.
  keys=['1'*n]
  while len(keys)<=count:
   u=np.ones(n,dtype='i');u[rng.choice(n,n//2,replace=False)]=-1
   s=''.join(str(int(v>0))for v in u*u[0])
   if s not in keys:keys.append(s)
  out1={q:[]for q in keys}
  for h,a,b in bands(r):
   i0,z,w=maps(data,h/24.)
   if not np.any(w>0.):continue
   for pattern in keys:
    x=z.copy()
    for bit,seq in zip(pattern,data):
     if bit=='0':x[seq[5]-i0:seq[6]+1-i0]*=-1.
    for j,m,pin,lo,hi,bins in intervals(r,a,b):
     assert j==m==0
     _,hits=one(x,w,lo,hi,h,j,m,pin,bins)
     out1[pattern].extend(decode(y,i0,len(x),h)for y in hits)
  ref=load(root/'scan'/f'{k}.json')
  for i,q in enumerate(keys):
   for sign,key in [(1,'dip'),(-1,'bright')]:
    best=ranked(out1[q],sign,1)[0]
    if i==0:assert best==ref['linear_'+key][0]
    out.append(dict(KIC=k,draw=i,pattern=q,quarters=' '.join(str(v[0]['q'])for v in data),sign=sign,peak=best['rank'],score=best['z'],period=best['P']))
  print(k,len(data),len(keys),round(max(x['peak']for x in out if x['KIC']==k and x['draw']==0),2),round(max(x['peak']for x in out if x['KIC']==k and x['draw']>0),2),flush=True)
 save(root/'map_null.csv',out)
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
