"""Flag matching clocks in distant sky directions from either sign in discovery."""
from pathlib import Path
import csv,json,itertools,math,sys
D=Path(__file__).resolve().parent
def review(folder,limit=12):
 stars={v['KIC']:v for v in csv.DictReader((D/'roster.csv').open())}
 indexes={}
 for k in stars:
  p=folder/f'{k}.json'
  if not p.is_file():continue
  x=json.loads(p.read_text())
  indexes[k]=[dict(v,choice=i+1)for which in ['dip','bright']for i,v in enumerate(x[which][:limit])if v['rank']>5.65]
 output=[]
 for k,l in itertools.combinations(indexes,2):
  lq=set(stars[k]['train'].split())&set(stars[l]['train'].split())
  if len(lq)<2:continue
  for a,b in itertools.product(indexes[k],indexes[l]):
   p,e,d=a['P'],a['E'],a['d'];f,t,r=b['P'],b['E'],b['d']
   tol=.62*max(d,r);scale=.6*1050.
   if abs(p-f)*scale/max(p,f)>tol:continue
   e+=p*round((855.-e)/p);t+=f*round((855.-t)/f)
   gap=abs(((e-t)+f/2)%f-f/2)
   if gap>tol:continue
   u=dict(k=k,l=l,P=p,E=e,d=d,sign1=a['sign'],rank1=a['rank'],index1=a['choice'],paired_P=f,paired_E=t,paired_d=r,sign2=b['sign'],rank2=b['rank'],index2=b['choice'],gap_h=24.*gap,disjoint_directions=True,common_train=len(lq))
   output.append(u)
 return sorted(output,key=lambda z:-(z['rank1']+z['rank2']))
if __name__=='__main__':
 for name in sys.argv[1:]:
  x=review(D/name)
  print(name,len(x),[(v['k'],v['l'],round(v['P'],4),round(v['gap_h'],2),v['sign1'],v['sign2'])for v in x[:5]])
  o=D/(name.split('/')[0]+'_collisions.json');b=json.dumps(x,indent=1)+'\n'
  if o.exists():assert b==o.read_text()
  else:o.write_text(b)
