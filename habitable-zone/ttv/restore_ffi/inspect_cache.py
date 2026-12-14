"""Read-only audit of prior TGLC discovery products. All role and forecast ledgers stay intact."""
from pathlib import Path
import hashlib,json,io,csv,gzip,collections,itertools,re,os,sys,zlib
import numpy as np
D=Path(__file__).resolve().parent;R=D.parent.parent;A=R/'ffi';B=R/'ffi2';C=R/'astra-exoplanets/habitable-zone'
orig=B/'cache_inventory'
def sha(b):return hashlib.sha256(b).hexdigest()
def checked(p):
 assert p.is_file()and p.resolve()==p and not p.is_symlink()
 return p.read_bytes()
def h(p):return sha(checked(p))
def csvread(p):return list(csv.DictReader(io.StringIO(gzip.decompress(checked(p)).decode())))
def export(rows,p):
 raw=io.StringIO();w=csv.DictWriter(raw,list(rows[0]));w.writeheader();w.writerows(rows)
 with p.open('xb')as f:f.write(gzip.compress(raw.getvalue().encode(),mtime=0))
def fold(g):return hashlib.sha256(str(g).encode()).digest()[0]%2
def old():
 index=orig/'index.json';assert h(index)==h(C/'ffi2/cache_inventory/index.json')=='70cc08fe9ece8505d94630a5976119569bd31dcf8fa109021008d101b358c695'
 catalog=json.loads(checked(index))
 for n,digest in catalog['sha256'].items():assert h(orig/n)==h(C/'ffi2/cache_inventory'/n)==digest
 roster=csvread(orig/'train.csv.gz');products=csvread(orig/'public.csv.gz')
 assert len(roster)==3680 and len(products)==41496
 by=collections.defaultdict(dict)
 for x in products:
  a=by[x['source_id']];assert x['s']not in a;a[x['s']]=x
 return roster,by
def frozen(roster):
 keep=set();members=set();digests=set();banks={};seals={};oldrefs=set()
 def bank(p,source):
  if not p.exists():return
  with np.load(p,allow_pickle=False)as d:
   key='sources'if 'sources'in d else 'ids'
   gids=set(str(int(x))for x in d[key].tolist())
  members.update(gids)
  banks[p.relative_to(R).as_posix()]=dict(sha256=h(p),members=len(gids),basis=source)
 for root,sub in [(B,'forecasts'),(A,'predictions')]:
  for p in sorted((root/sub).glob('*.json')):
   x=json.loads(checked(p));g=p.name.split('.')[0];assert g.isdigit();keep.add(g)
   digest=h(p);assert digest==p.with_suffix('.sha256').read_text().split()[0],p
   counterpart=C/root.name/sub/p.name
   if not counterpart.exists()and root==A:counterpart=C/'ffi/compact/predictions'/p.name
   assert h(counterpart)==digest
   seals[p.relative_to(R).as_posix()]=digest
   digests.update(x['hashes'].values())
   for v,q in x.get('detector_refs',{}).items():
    if q['old']:oldrefs.add(v);digests.update([q['npz'],q['meta']])
   for n,c in x['hashes'].items():
    if n.startswith(('cameras/','cross_basis/','basis/'))and n.endswith('.npz'):
     assert h(root/n)==c;bank(root/n,'frozen')
 assert len(seals)==63
 keep.update(oldrefs)
 # Preserve any full raw input to an original camera correction for a priority, control, or forecast.
 # The archives only require the aggregate banks, but retain those source arrays too.
 for r in roster:
  g=r['source_id']
  if r['role']=='preserve'and set(r['reasons'].split())-{'ffi2_camera','ffi_camera'}:
   keep.add(g);m=A/'train'/(g+'.json')
   assert h(m)==r['meta_sha256']
   obj=json.loads(checked(m))
   for n,v in obj['sectors'].items():
    cam=v['header']['CAMERA'];bank(A/'basis'/f's{int(n):02d}_{cam}_{1-fold(g)}.npz','protected-direction')
 return keep,members,digests,dict(banks=banks,forecast_hashes=seals,older_frozen_references=len(oldrefs),direct_or_promoted=len(keep),aggregate_members=len(members))
def check_B():
 f=B/'offload/counts.json';assert h(f)=='3b145742f210451098c224afd66bd6c116bd91c4d0484c9bae8170ffbd654f62'
 checks=json.loads(checked(f))['attested']
 for n in ('offload/all.csv.gz','offload/keep.csv.gz','tables/products.csv.gz','tables/directions.csv.gz','roles.csv.gz','roster.csv','split.json'):
  assert checks[n]==h(B/n)
 keep=csvread(B/'offload/keep.csv.gz');present={n.relative_to(B).as_posix()for n in (B/'discovery').glob('*.npz')}
 assert present=={v['source']for v in keep}and len(present)==1923
 total=0
 for v in keep:
  p=B/v['source'];assert h(p)==v['npz_sha256']==v['repacked_sha256'] and h(p.with_suffix('.json'))==v['metadata_sha256'];total+=p.stat().st_blocks*512
 return dict(retained=len(keep),allocated=total,offload_candidates=0)
def rows():
 roster,products=old();keep,members,signed,log=frozen(roster)
 present={n.stem for n in (A/'train').glob('*.npz')}
 assert present=={v['source_id']for v in roster if v['role']=='preserve'}and len(present)==2457
 candidates=[];sources=[];counts=collections.Counter();volume=collections.Counter()
 for v in roster:
  g=v['source_id'];p=A/'train'/f'{g}.npz';m=p.with_suffix('.json')
  assert h(m)==v['meta_sha256']
  if g not in present:continue
  data=checked(p);s=p.stat()
  assert sha(data)==v['sha256'] and s.st_nlink==1
  reasons=set(v['reasons'].split())
  if g in keep or g in members or v['sha256']in signed or v['meta_sha256']in signed:continue
  if not reasons or not reasons<={'ffi2_camera','ffi_camera'}:continue
  if int(v['missing'])or int(v['received'])<=0:continue
  meta=json.loads(checked(m));assert str(meta['source_id'])==g and meta['extraction_sha256']==v['sha256'] and not meta['fail']
  assert list(meta['sectors'])==list(products[g])and len(products[g])==int(v['received'])
  for sec,z in meta['sectors'].items():
   a=products[g][sec];d=z['header'];assert 1<=int(sec)<=55 and d['SECTOR']==int(sec) and str(d['GAIADR3'])==g
   assert a['url']==z['url']and a['sha256']==z['sha256']and len(a['sha256'])==64 and int(a['bytes'])==z['size']
   assert '/tglc/'in z['url']
   sources.append(a)
  group='second_only'if reasons=={'ffi2_camera'}else 'older_unspecified_bank'
  counts[group]+=1;volume[group]+=s.st_blocks*512
  candidates.append(dict(source_id=g,scope=group,reasons=v['reasons'],received=v['received'],bytes=s.st_size,allocated=s.st_blocks*512,ino=s.st_ino,sha256=v['sha256'],meta_sha256=v['meta_sha256']))
 log.update(groups=dict(counts),allocated=dict(volume),source_files=len(sources),source_bytes=sum(int(x['bytes'])for x in sources),firstrun_kept=len(present)-len(candidates),python=sys.version.split()[0],numpy=np.__version__,zlib=zlib.ZLIB_RUNTIME_VERSION)
 print(log['groups'],log['allocated'],len(candidates),len(sources),log['source_bytes'],len(log['banks']),flush=True)
 return candidates,sources,log
if __name__=='__main__':
 assert __debug__
 a,b,doc=rows();doc['secondrun']=check_B()
 print(doc['secondrun'])
 export(a,D/'eligible.csv.gz');export(b,D/'public.csv.gz')
 doc['sha256']={x:h(D/x)for x in ['eligible.csv.gz','public.csv.gz','inspect_cache.py']}
 with (D/'inventory.json').open('x')as f:json.dump(doc,f,indent=1);f.write('\n')
 print('ledger',h(D/'inventory.json'))
