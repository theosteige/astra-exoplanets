"""Measure detection sensitivity in seven selected discovery light curves and paired signs."""
from scan import *
from design import save
def run(root):
 out=[];controls=[];sizes=[]
 for choice in load(BASE/'injection_plan.json')['plans']:
  k=choice['KIC'];r={'KIC':k,'varying':bool(choice['k']),'Rp':choice['Rp'],'P':choice['P'],'d':choice['d'],'amplitude_h':math.hypot(choice['A'],choice['B'])*24,'expected':choice['training']}
  for side,pol in [('positive','dip'),('negative','bright')]:
   a=load(root/(side+str(round(10.*choice['Rp'])))/f'{k}.json');assert a['truth']==choice
   t=dict(**r,sign=1 if side=='positive'else -1)
   for group in ['linear','offset','smooth']:
    key=group+'_'+pol;which=match(choice,a[key]);assert which==a['rank_'+key]
    t[group]=which;t[group+'_strength']=a[key][which-1]['rank']if which else 0.
   out.append(t)
 for k,r in allocation()[0].items():
  a=load(root/'scan'/f'{k}.json')
  sizes.append(dict(KIC=k,science=int(r['science']),linear=a['trials']['linear'],offset=a['trials'].get('offset',0),smooth=a['trials'].get('smooth',0)))
  if r['control']:
   controls.append(dict(KIC=k,planet=r['control'],P=a['truth']['P'],**{key:v for key,v in a.items()if key.startswith('rank_')}))
 save(root/'injection_rows.csv',out);save(root/'discovery_grids.csv',sizes);save(root/'control_rows.csv',controls)
 print('Known positives',len(controls),'linear rank 1',sum(c['rank_linear_dip']==1 for c in controls),'mirror',sum(bool(c['rank_linear_bright']or c['rank_offset_bright'])for c in controls))
 print('Science grid including both tails',[(key,sum(v[key]for v in sizes if v['science']))for key in ['linear','offset','smooth']])
 for varying in [False,True]:
  for sign in [1,-1]:
   a=[v for v in out if v['varying']==varying and v['sign']==sign]
   print('timing',varying,'sign',sign,'n',len(a),'linear',sum(bool(v['linear'])for v in a),'offset',sum(bool(v['offset'])for v in a),'smooth',sum(bool(v['smooth'])for v in a),'either',sum(bool(v['linear']or v['offset']or v['smooth'])for v in a),'first',sum(v['linear']==1 or v['offset']==1 or v['smooth']==1 for v in a),'added',sum(not v['linear']and bool(v['offset']or v['smooth'])for v in a))
 for rad in [1.3,1.6,2.3]:
  hits=[sum(bool(v['linear']or v['offset']or v['smooth'])for v in out if v['Rp']==rad and v['sign']==sign)for sign in [1,-1]]
  print('Rp',rad,'/(10,10)',*hits)
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
