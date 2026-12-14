"""Exact local pre-screen before release. Source-level flags require inspection."""
from proposed import *
import subprocess,bisect,zipfile,collections
ROOT=D.parent.parent
OLD=Path(os.environ['OLD'])
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def inputs():
 paths=[*sorted((ROOT/'refs').glob('*.md')),*sorted((ROOT/'refs').glob('*_tree.txt')),*sorted((ROOT/'ffi/repository').glob('*records.zip')),OLD/'ref/prior_scan/h24033274_exoplanets_zenodo.zip',OLD/'ref/nasa_toi.dat',OLD/'ref/exo_ctoi.dat',OLD/'ref/exo_toi.dat',OLD/'ref/eumemic_candidates_allsky.csv',OLD/'results/ps_compact.csv',*sorted((ROOT/'refs/lastovka').glob('*_table.txt'))]
 return paths
def records(p):
 if p.suffix=='.zip':
  if p.parent.name=='repository':assert digest(p)==json.loads(p.with_suffix('.meta.json').read_text())['sha256']
  text=('.md','.json','.csv','.txt','.py','.ipynb','.yaml','.yml','.toml','.js','.ts','.astro','.html','.tsx','.tex','.jsonl','.rst','.dat','.table','.tbl')
  with zipfile.ZipFile(p)as z:
   for n in z.namelist():
    if n.lower().endswith(text):yield n,n.encode()+b'\n'+z.read(n)
 else:yield p.name,p.read_bytes()
def combined():
 p,u=initial();a=pd.read_csv(D/'exposures.csv',dtype={'GAIA_DR2_ID':str})
 q=p.merge(a,left_on='key',right_on='SOURCE_ID',validate='1:1')
 assert (q.name_2mass==q.TWOMASS_ID).all()and(q.npts==q.NPTS).all()
 terms={}
 for o in q.itertuples():
  raw=[str(o.source_id),str(o.GAIA_DR2_ID),o.name_2mass,o.key]
  if o.tic2:raw.append(str(o.tic2))
  terms[o.key]=[x for x in raw if x not in ('','nan','0')]
 return terms
def check(terms):
 h={};hits={k:[]for k in terms}
 alias=collections.defaultdict(set)
 for k,row in terms.items():
  for v in row:alias[v.lower().encode()].add(k)
 args=['rg','--no-config','--threads','1','--no-filename','--no-line-number','--text','--byte-offset','-F','-i','-o']
 for k in alias:args+=['-e',k.decode()]
 args+=['-']
 for p in inputs():
  blob=bytearray();off=[];ids=[]
  for n,b in records(p):
   off.append(len(blob));ids.append(n);blob.extend(b);blob.extend(b'\n')
  h[p.name]=dict(sha256=digest(p),objects=len(ids))
  g=subprocess.run(args,input=bytes(blob),stdout=subprocess.PIPE)
  if g.returncode not in (0,1):g.check_returncode()
  for rec in g.stdout.splitlines():
   a,v=rec.split(b':',1);i=int(a);key=v.lower()
   assert blob[i:i+len(key)].lower()==key
   if (i and 48<=blob[i-1]<=57)or 48<=blob[i+len(key)]<=57:continue
   member=ids[bisect.bisect_right(off,i)-1];item=[p.name,member,v.decode()]
   for k in alias[key]:
    if item not in hits[k]:hits[k].append(item)
  print(p.name,len(ids),sum(map(len,hits.values())),flush=True)
 return dict(sources=h,terms=terms,hits=hits)
if __name__=='__main__':
 output=check(combined())
 print([(k,v[:1])for k,v in output['hits'].items()if v][:10])
 (D/'prior.json').write_text(json.dumps(output,indent=1)+'\n')
