"""Exact alias screen over the current public catalog, summary and repository data."""
from single_prior import *
import subprocess,zipfile,bisect
def files():
 base=Path(os.environ['OLD'])/'ref'
 return [*sorted(Path('../refs').glob('*.md')),*sorted(Path('../refs').glob('*_tree.txt')),*sorted(Path('../ffi/repository').glob('*records.zip')),base/'prior_scan/h24033274_exoplanets_zenodo.zip',base/'nasa_toi.dat',base/'exo_ctoi.dat',*sorted(Path('../refs/lastovka').glob('*_table.txt'))]
def records(p):
 if p.suffix=='.zip':
  if p.parent.name=='repository':assert digest(p)==load(p.with_suffix('.meta.json'))['sha256']
  keys=('.md','.json','.csv','.txt','.py','.ipynb','.yaml','.yml','.toml','.js','.ts','.astro','.html','.tsx','.tex','.jsonl','.rst','.dat','.table','.tbl')
  with zipfile.ZipFile(p)as z:
   for n in z.namelist():
    if n.lower().endswith(keys):yield n,n.encode()+b'\n'+z.read(n)
 else:yield p.name,p.read_bytes()
def run():
 terms=load(Q/'alias.json')
 alias={}
 for num,v in terms.items():
  names=v['terms']+[f'KIC{v["kic"]}',f'Kepler Object of Interest {num}',f'KOI{num}',str(v['kic'])]
  for k in names:alias[k.lower().encode()]=num
 args=['rg','--no-config','--no-filename','--no-line-number','--text','--byte-offset','-F','-i','-o']
 for k in alias:args+=['-e',k.decode()]
 args+=['-']
 hist={};hits={k:[]for k in terms}
 for p in files():
  blob=bytearray();offset=[];ids=[]
  for n,b in records(p):
   offset.append(len(blob));ids.append(n)
   blob.extend(b);blob.extend(b'\n')
  hist[p.name]=dict(sha256=digest(p),objects=len(ids))
  g=subprocess.run(args,input=bytes(blob),stdout=subprocess.PIPE)
  if g.returncode not in (0,1):g.check_returncode()
  for rec in g.stdout.splitlines():
   a,k=rec.split(b':',1);i=int(a);key=k.lower()
   assert blob[i:i+len(k)].lower()==key
   if i and 48<=blob[i-1]<=57 or 48<=blob[i+len(k)]<=57:continue
   member=ids[bisect.bisect_right(offset,i)-1];obj=[p.name,member,k.decode()]
   if obj not in hits[alias[key]]:hits[alias[key]].append(obj)
  print(p.name,len(ids),sum(map(len,hits.values())),flush=True)
 tce=readcat('tce.csv.gz'); s=prepare()
 catalog={}
 for r in s.itertuples():
  z=tce[tce.kepid==r.KIC];catalog[r.num]=z.tce_period.tolist()
 save(Q/'local_archive.json',dict(utc=utc(),hits=hits,sources=hist,dr25_tce=catalog,dr25_receipt=load(str(REFS/'tce.csv.gz')+'.meta')))
if __name__=='__main__':run()
