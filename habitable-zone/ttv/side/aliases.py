"""Match both TIC and 2MASS catalog positions in the Kepler scene. Exclude time series."""
from stage import *
import metadata,requests
S=D/'labels';S.mkdir(exist_ok=True);metadata.P=S
def query(r,cat):
 k=r['KIC'];a,b=point(r,2000.)
 options={'tic':('IV/39/tic82','TIC,RAJ2000,DEJ2000,GAIA,KIC,Tmag,2MASS'),'jhk':('II/246/out','2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,Rflg,Bflg,Cflg,Xflg,Aflg')}
 table,cols=options[cat]
 p={'-source':table,'-out':cols,'-out.max':210,'-c':f'{a:.8f} {b:+.8f}','-c.rs':18.}
 b=metadata.fetch(cat+'_'+k+'.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',p,cap=320000)
 if not b or b'#ERROR'in b:return []
 lines=[x for x in b.decode().splitlines()if x.strip()and not x.startswith('#')]
 if len(lines)<4:return []
 return [{t:s.strip()for t,s in row.items()}for row in csv.DictReader([lines[0],*lines[3:]],delimiter='\t')]
def match2(rows,scene):
 v={}
 for mode in ['x','d']:
  src=scene[mode]
  f=lambda z:sep(src,dict(ra=z['RAJ2000'],dec=z['DEJ2000']),2000.)
  nearest=min(rows,key=f)
  v[mode]=dict(nearest,delta=f(nearest))
 return v
def run():
 scenes=load(D/'scenes.json')
 a={}
 for r,sc in zip(base(),scenes):
  k=r['KIC'];assert k==sc['KIC']
  try:
   u=query(r,'tic');w=query(r,'jhk');t=match2(u,sc);n=match2(w,sc)
   a[k]=dict(tic=t,jhk=n,n_tic=len(u),n_jhk=len(w))
   print(k,t['x']['KIC']==k,t['d']['KIC']==r['donor'],t['x']['TIC'],n['x']['Kmag'],n['x']['Qflg'],n['x']['Cflg'],n['x']['Bflg'],round(n['x']['delta'],2),flush=True)
  except Exception as e:print('ERROR',k,repr(e)[:118],flush=True)
 p=D/f'aliases_{len(a)}.json'
 if p.exists():assert load(p)==a
 else:save(p,a)
if __name__=='__main__':run()
