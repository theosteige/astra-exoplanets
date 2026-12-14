"""Assess standalone Kepler timing clocks using stellar and community metadata only."""
from single_feasibility import *
import metadata,priorities
from bs4 import BeautifulSoup
def prepare():
 q=pd.read_csv(Q/'singles.csv')
 a=q[(q.Nt>=12)&((q['T']<=4600)|((q.SNR>=9)&(q.koi_prad<9)))].copy()
 a=a[~a.num.eq(5727)]  # Kepler-140 only 5.34 arcsec away
 a=a[~a.num.eq(227)] # prior published multi-model case
 return a
def tic_lookup(q):
 metadata.P=Q
 tic={}
 pub=readcat('ps.csv.gz')
 for r in q.itertuples():
  cat=pub[pub.pl_name==r.kepler_name]
  if not cat.empty:
   c=cat.iloc[0]
   if pd.notna(c.tic_id)and pd.notna(c.gaia_dr3_id):
    tic[r.KIC]=dict(KIC=r.KIC,tic=c.tic_id.split()[-1],gaia=c.gaia_dr3_id.split()[-1],source='ps.csv.gz')
    continue
  b=fetch(f'cone_{r.KIC}.tsv',V,{'-source':'IV/39/tic82','-out':'TIC,RAJ2000,DEJ2000,GAIA,KIC,Tmag','-out.max':150,'-c':f'{r.ra:.8f} {r.dec:+.8f}','-c.rs':15})
  assert b and b'#ERROR'not in b
  lines=[line for line in b.decode().splitlines()if line.strip()and not line.startswith('#')]
  if len(lines)<4:continue
  tbl=pd.read_csv(io.StringIO('\n'.join(lines)),sep='\t',dtype=str).iloc[2:]
  d=tbl[tbl.KIC.str.strip()==str(r.KIC)]
  pts=[]
  for v in d.itertuples():
   dist=np.linalg.norm(xyz([r.ra],[r.dec])-xyz([float(v.RAJ2000)],[float(v.DEJ2000)]))*206264.806
   pts.append(dict(KIC=r.KIC,tic=v.TIC.strip(),gaia=v.GAIA.strip()if isinstance(v.GAIA,str)else'',Tmag=float(v.Tmag),distance=float(dist),source='IV/39/tic82'))
  if not pts:print('TIC missing',r.KIC);continue
  m=min(pts,key=lambda z:z['distance'])
  if m['distance']>5 or len(pts)>1:print('Review',r.KIC,pts)
  tic[r.KIC]=m
 save(Q/'tic.json',tic)
 return tic
def make():
 q=prepare();tic=tic_lookup(q)
 pub=readcat('ps.csv.gz');alias={}
 for r in q.itertuples():
  ids=tic.get(r.KIC,{})
  name=r.kepler_name.rsplit(' ',1)[0]if isinstance(r.kepler_name,str)else None
  arr=[name,f'KOI-{r.num}',f'KOI {r.num}',f'K{r.num:05d}',f'KIC {r.KIC}',f'TIC {ids["tic"]}'if 'tic'in ids else None,ids.get('tic'),ids.get('gaia'),r.tm_designation[7:],r.tm_designation[6:]]
  alias[r.num]=dict(kic=r.KIC,tic=ids.get('tic'),gaia=ids.get('gaia'),terms=[x for x in arr if x])
 save(Q/'alias.json',alias)
 print(len(q),len(tic))
def archive():
 alias={int(k):v for k,v in load(Q/'alias.json').items()}
 priorities.BASE=Q
 priorities.archive(alias)
def community():
 metadata.P=Q
 folder=Q/'comm';folder.mkdir(exist_ok=True)
 results={}
 for num,s in load(Q/'alias.json').items():
  tic=s['tic']
  if not tic:continue
  b=fetch('comm/'+num+'.json',f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json')
  if not b:print('no resp',num,flush=True);continue
  try:
   j=json.loads(b);assert str(j['basic_info']['tic_id'])==str(tic)
   fields={k:len(v or [])for k,v in j.items()if k in ['tois','ctois','planet_parameters','files','notes','spectroscopy']or'note'in k or'tag'in k}
   results[num]=dict(names=j['basic_info']['star_names'],counts=fields,parameter_keys=list(j['planet_parameters'][0])if j.get('planet_parameters')else[])
   print(num,fields,flush=True)
  except Exception as e:print(num,type(e).__name__,flush=True)
  save(Q/'community.json',results);time.sleep(.5)
if __name__=='__main__':
 for mode in sys.argv[1:]:{'prepare':make,'local':archive,'community':community}[mode]()
