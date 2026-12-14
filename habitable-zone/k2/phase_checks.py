"""Predetermined signs and clocks measured on disjoint byte-range PDC subsets."""
from joint import *
from phase_ranges import product_reduced,selected,OUT as FINDINGS
from scan_pdc import measure
from depth_stress import save

def assess(v,c,t,y,u,tag='PDC'):
 rows=[];ev=[]
 for qual,mask in [('strict',0),('hard',1130799)]:
  good=(u==0)if mask==0 else(u&mask)==0
  x=t[good];z=(y[good]/np.median(y[good])-1.)*1.e6
  sig=max(8.,mad(np.diff(z)[np.diff(x)<CAD*1.5])*.70710678)
  for deg in [1,2]:
   res,events=measure([(c,x,z,sig)],v,degree=deg)
   if not res:continue
   labels=dict(epic=int(v['epic']),sign=int(v['sign']),source=tag,qual=qual,order=deg)
   rows.append(dict(**labels,p=v['period'],r=v['estimate_rp'],flux=v['estimate_s'],**res))
   ev.extend(dict(**labels,**a) for a in events)
   if qual=='hard'and deg==2:print(int(v['epic']),int(v['sign']),tag,round(v['period'],3),np.round([res[k]for k in ['z','drop','worst','chi']],2),[round(a['z'],1)for a in events],flush=True)
 return rows,ev
def run(cached=False,label='mast'):
 entries=[];events=[];sources={}
 for r in selected():
  e,c=r['epic'],r['camp'];q=A/f'phase/{e}_{c}_{label}.csv.json'
  if cached and not q.exists():continue
  t,y,u,m=product_reduced(e,label)
  a,b=assess(r['trial'],c,t,y,u,'PDC'if label=='mast'else'FCOR')
  entries+=a;events+=b;sources[str(e)]=m
 if not cached:
  save(FINDINGS/(label+'.csv'),entries);save(FINDINGS/(label+'_events.csv'),events)
  path=FINDINGS/(label+'_sources.json')
  if not path.exists():write(path,(json.dumps(sources,indent=2)+'\n').encode())
  else:
   for e,r in json.loads(path.read_bytes()).items():assert r['sha256']==sources[e]['sha256']
if __name__=='__main__':run('--cached'in sys.argv,'ever'if '--ever'in sys.argv else'mast')
