"""Screen seasonal aliases against accessible public catalog snapshots. Run from ttv."""
from identity import D,K,read as rows,digest as sha,json,hashlib
from pathlib import Path
REF=K
read=lambda p:json.loads(p.read_text())
digest=lambda p:sha(p.read_bytes())
import subprocess,zipfile,bisect,os
def files():
 base=Path(os.environ['OLD'])/'ref';ref=Path('../refs')
 return [*sorted(ref.glob('*.md')),*sorted(ref.glob('*_tree.txt')),*sorted(Path('../ffi/repository').glob('*records.zip')),base/'prior_scan/h24033274_exoplanets_zenodo.zip',base/'nasa_toi.dat',base/'exo_ctoi.dat',*sorted((ref/'lastovka').glob('*_table.txt')),*sorted((ref/'publication').glob('*.zip'))]
def records(p):
 if p.suffix=='.zip':
  if p.parent.name=='repository':assert digest(p)==read(p.with_suffix('.meta.json'))['sha256']
  keys=('.md','.json','.csv','.txt','.py','.ipynb','.yaml','.yml','.toml','.js','.ts','.astro','.html','.tsx','.tex','.jsonl','.rst','.dat','.table','.tbl','.tsv')
  with zipfile.ZipFile(p)as z:
   for n in z.namelist():
    if n.lower().endswith(keys):yield n,n.encode()+b'\n'+z.read(n)
 else:yield p.name,p.read_bytes()
def source():
 extra=read(D/'aliases.json')
 alias={};terms={}
 for r in rows(D/'identities.csv'):
  k=int(r['KIC']);s=[str(k),f'KIC {k}',f'KIC{k}',f"TIC {r['TIC']}",str(r['TIC']),r['dr4'],r['GaiaDR3']]
  for v in [r['2MASS'],r['tm_designation']]:
   if v:s.extend([v,v.lstrip('J')])
  for t in rows(D/'kois.csv'):
   if t['kepid']!=str(k):continue
   koi=int(t['kepoi_name'].split('.')[0][1:])
   s.extend([f'KOI-{koi}',f'KOI {koi}',f'KOI{koi}',t['kepoi_name']])
   if t['kepler_name']:s.append(t['kepler_name'].split()[0])
  if str(k)not in extra:continue
  s=extra[str(k)]['aliases']+[extra[str(k)]['dr4']]
  terms[k]=[v for v in dict.fromkeys(s)if len(v)>=6]
  for name in terms[k]:alias.setdefault(name.lower().encode(),set()).add(k)
 args=['rg','--no-config','--threads','1','--no-filename','--no-line-number','--text','--byte-offset','-F','-i','-o']
 for k in alias:args+=['-e',k.decode()]
 args+=['-'];hist={};hits={k:[]for k in terms}
 def scan(blob,offset,ids):
  if not blob:return
  g=subprocess.run(args,input=bytes(blob),stdout=subprocess.PIPE)
  if g.returncode not in (0,1):g.check_returncode()
  for rec in g.stdout.splitlines():
   a,k=rec.split(b':',1);i=int(a);key=k.lower()
   assert blob[i:i+len(k)].lower()==key
   if (i and 48<=blob[i-1]<=57)or(i+len(k)<len(blob)and 48<=blob[i+len(k)]<=57):continue
   member=ids[bisect.bisect_right(offset,i)-1];obj=[p.name,member,k.decode()]
   for j in alias[key]:
    if obj not in hits[j]:hits[j].append(obj)
 for p in files():
  blob=bytearray();offset=[];ids=[];size=0
  for n,b in records(p):
   offset.append(len(blob));ids.append(n);size+=1
   blob.extend(b);blob.extend(b'\n')
   if len(blob)>12_000_000:scan(blob,offset,ids);blob=bytearray();offset=[];ids=[]
  scan(blob,offset,ids)
  with p.open('rb')as f:h=hashlib.file_digest(f,'sha256').hexdigest()
  hist[p.name]=dict(sha256=h,objects=size)
  print(p.name,size,sum(map(len,hits.values())),flush=True)
 s=list(rows(REF/'ps.csv.gz'))
 ps={}
 for r in rows(D/'identities.csv'):
  q=[v for v in s if v['tic_id'].split(' ')[-1]==r['TIC']or v['gaia_dr3_id'].split(' ')[-1]in {z for z in (r['dr4'],r['GaiaDR3'])if z}]
  if q:ps[r['KIC']]=q
 (D/'additional.json').write_text(json.dumps(dict(terms=terms,hits=hits,sources=hist,confirmed=ps),indent=1)+'\n')
 print('Nonempty groups',[(k,len(v))for k,v in hits.items()if v],'confirmed',list(ps))
if __name__=='__main__':source()
