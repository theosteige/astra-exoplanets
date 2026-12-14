"""Post-discovery stress tests of the stellar prior and the Q8 amplitude correction.

Use spent discovery only. No held flux or data-dependent choice of future dates.
"""
import filtering
from evidence import *
from design import D,load,table
import zipfile
def edge(T,R,M):
 y=T-5780.;L=R**2*(T/5772.)**4
 def period(c):return 365.256*(L/sum(v*y**i for i,v in enumerate(c)))**.75/math.sqrt(M)
 return [period([1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]),period([.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]),T,R,M,L]
def models():
 with zipfile.ZipFile(D/'catalogs.zip')as z:lines=z.read('static/ullman2.tsv').decode().splitlines()
 i=next(i for i,n in enumerate(lines)if n.startswith('recno'))
 t=list(csv.DictReader([lines[i]]+[l for l in lines[i+3:]if l.strip()and not l.startswith('#')],delimiter='\t'))
 rows={}
 for u in t:
  k=int(u['KIC'])
  if k not in (12784248,10273058,5855479):continue
  rows[k]=edge(*[float(u[j])for j in ['Teff','R*','M*']])
 assert len(rows)==3
 s=load(D/'cross_star.json')
 rows[5615394]=edge(*[float(s[j])for j in ['teff','rad','mass']])
 return rows
def variant(kind):
 def adjust(k,disk):
  for z,t,s,p in loaded(k,disk):
   if kind=='without8'and z['q']==8:continue
   if kind=='aperture':
    # Normalized SAP irrespective of pipeline crowd estimate, preserving native data weights.
    yield dict(z,CROWDSAP=1.),t,s,s
   else:yield z,t,s,p
 return adjust
def run(root):
 m=models();r=allocation()[0];dest=root/'stress';dest.mkdir(exist_ok=True)
 for k,w in r.items():
  for kind in ['inner','aperture','without8']:
   v=dict(w)
   if kind=='inner':
    if k not in m or m[k][0]>=float(w['pmin']):continue
    p,o,T,R,M,L=m[k];v.update(pmin=p,pmax=float(w['pmin']),P=p,End=o,T=T,R=R,M=M,L=L)
   elif k not in (12784248,8611599):continue
   target=dest/f'{k}_{kind}.json'
   filtering.loaded=variant(kind)
   try:
    d=prepare(k,root/'derived')
    if not target.is_file():
     trial=detect(v,root/'derived',rich=True)
     atomic(target,(json.dumps(dict(model=v,trial=trial),indent=1,allow_nan=False)+'\n').encode())
    trial=load(target)['trial']
    result=list(evaluate(d,k,v,trial,[]))
   finally:filtering.loaded=loaded
   print(k,kind,round(float(v['pmin']),4),round(float(v['pmax']),4),flush=True)
   for sign in (1,-1):
    c=[x for x in result if x['sign']==sign and tier(x)]
    print(' n',sign,len(c),[(x['choice'],round(x['P'],5),round(x['nominal'],2),round(criterion(x),2))for x in sorted(c,key=criterion,reverse=True)[:3]],flush=True)
   cols=list(dict.fromkeys(q for u in result for q in u))
   if cols:
    w0=io.StringIO();wr=csv.DictWriter(w0,fieldnames=cols);wr.writeheader();wr.writerows(result)
    a=dest/f'{k}_{kind}.csv.gz';buf=gzip.compress(w0.getvalue().encode(),mtime=0)
    if a.exists():assert buf==a.read_bytes()
    else:atomic(a,buf)
if __name__=='__main__':run(Path(os.environ.get('OPAL_ROOT',str(BASE))))
