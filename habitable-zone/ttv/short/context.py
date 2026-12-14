"""Stellar and scheduling comparisons from published catalog estimates, no new data files."""
from design import *
from statistics import median
def mission():
 # Published quarter-level start/stop bounds from earlier Frontier training receipts only.
 p=TT/'frontier/receipts.jsonl.gz';obs=[]
 with gzip.open(p,'rt')as f:
  for line in f:
   a=json.loads(line);assert a['allocation']=='d76b9552d6dc9d6d8214b9ad8e3010ba5de95382ae1186a3c7b1def014324389'
   obs.extend(a['sources'])
 assert len(obs)==2442
 out=[]
 for q in range(1,18):
  h=[v for v in obs if v['q']==q]
  out.append(dict(q=q,start=median(v['TSTART']for v in h),end=median(v['TSTOP']for v in h),count=len(h),sha256=digest(p)))
 save(D/'calendar.csv',out)
def select(p,ids):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:
  it=(line for line in f if line.strip()and not line.startswith('#'))
  head=next(it).rstrip('\n').split('\t')
  m=head.index('KIC');data={}
  for row in it:
   v=row.rstrip('\n').split('\t')
   if v[m].strip()in ids:data[v[m].strip()]={a:b.strip()for a,b in zip(head,v)}
  return data
def reduce():
 ids={o['KIC']for o in rows(D/'roster.csv')}
 k=select(REF/'input.tsv.gz',ids);ber=select(REF/'tempered.tsv.gz',ids);g=select(TT/'frontier/gkr_red.tsv',ids)
 out=[]
 for i in sorted(ids):
  m=g.get(i,{});v=k.get(i,{});b=ber.get(i,{})
  out.append(dict(KIC=i,K=v.get('Ksmag'),plx=v.get('plx'),ruwe=v.get('RUWE'),ncomp=v.get('Ncomp'),plx3=m.get('plxc'),ext=m.get('ExtA0'),bt=b.get('Teff'),br=b.get('Rad'),bm=b.get('Mass'),bl=b.get('Lum'),gof=b.get('GOF')))
 save(D/'mk_inputs.csv',out)
def val(a):
 try:v=float(a)
 except (TypeError,ValueError):return None
 if math.isfinite(v):return v
def bound(T,R,M,L=None):
 if not T or not R or not M or T<2600. or T>7200. or M<=0. or R<=0.:return [None,None,None]
 if not L:L=R**2*(T/5772.)**4
 def period(c):return round(365.256*(L/sum(a*(T-5780.)**i for i,a in enumerate(c)))**.75/math.sqrt(M),6)
 return [period([1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]),period([.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]),R]
def stellar(dest=D):
 # Comparisons are systematic sensitivity indicators. Raw DR4 parallax plus
 # approximate extinction in K is explicitly a cross-check, not a final fit.
 ast={r['source_id']:r for r in rows(D/'stellar.csv')}
 k={r['KIC']:r for r in rows(D/'mk_inputs.csv')};g=read(D/'cones.json')
 out=[]
 for v in rows(D/'roster.csv'):
  i=v['KIC'];d=k[i];w=ast[v['dr4']];z=g[i][0]
  table={};e={}
  def add(key,T,R,M,L=None):
   a,b,s=bound(T,R,M,L)
   if a:table[key]=(a,b,s)
   e.update({key+'_P':a,key+'_end':b,key+'_R':s})
  add('design',*map(float,[v['T'],v['R'],v['M']]))
  assert abs(table['design'][0]-float(v['P']))<.001
  add('gsp',*[val(w[k])for k in ['teff_gspphot','radius_gspphot','mass_gspphot']])
  add('flame',*[val(w[k])for k in ['teff_gspphot','radius_flame','mass_flame','lum_flame']])
  add('berger',*[val(d[k])for k in ('bt','br','bm')],10.**float(d['bl'])if val(d['bl'])is not None else None)
  p=val(z['parallax'])or val(d['plx3'])or val(d['plx']);t=val(z['teff'])or val(w['teff_gspphot'])
  mk=val(d['K']);ext=val(d['ext'])or 0.
  if p and p>0. and mk:mk=mk-10.+5*math.log10(p)-.114*ext
  else:mk=None
  R=M=None
  if mk and 4.6<=mk<=9.8:
   R=1.9515-.3520*mk+.0168*mk**2
   M=10.**sum(s*(mk-7.5)**j for j,s in enumerate([-.642,-.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4]))
  add('nearir',t,R,M);limits=list(zip(*table.values()))
  out.append(dict(KIC=i,models=len(table),Pmax=max(limits[0]),Pmin=min(limits[0]),Emax=max(limits[1]),Emin=min(limits[1]),Rmax=max(limits[2]),Rmin=min(limits[2]),MK=mk,MK_mass=M,**e))
 save(dest/'limits.csv',out)
 print('models',Counter(r['models']for r in out),'broad consistency',sum(r['Pmax']<r['Emin']for r in out),'variants Rmax>1.15Rmin',sum(r['Rmax']>1.15*r['Rmin']for r in out))
if __name__=='__main__':
 import sys
 if sys.argv[1:]==['reduce']:mission();reduce()
 stellar()
