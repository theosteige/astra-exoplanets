"""Stage an immutable self-contained offline reproduction copy, excludes all private roots."""
from pathlib import Path
import re,shutil,json,hashlib,sys
def load(n):return json.loads(Path(n).read_text())
def digest(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def exports():
 sealed=load('pre296/lock.json')
 uni=set(sealed['inputs'])|set(load('singles/allocation.json')['inputs'])
 for base in ['pre296','test296','train','singles']:
  uni.update(str(p)for p in Path(base).rglob('*')if p.is_file()and p.suffix not in ('.pyc','.log') and not p.name.startswith('.'))
 for ext in ('*.md','*.py','*.csv','*.json','requirements.txt','split.sha256'):uni.update(str(p)for p in Path('.').glob(ext))
 for ext in ['k1512_triple.html.meta.json','all_koi.csv','flags_*','shape.tsv*','availability.json','geometry.json','ground.json','observatories.json','hst_*.json','list_*.xml.meta.json','check_nt_*.tsv*','holczer2.tsv.meta.json','kane2.tsv.meta.json','gate4.tsv.meta.json','gate5.tsv.meta.json','exoclock_planet_directory.html.meta.json','priority/*.meta.json','priority/local.json','priority/aliases.json','priority/1422.json','priority/2529.json','priority/3444.json']:
  uni.update(str(p)for p in Path('metadata').glob(ext))
 for p in sorted(Path('proposal').glob('list_*.xml.meta.json')):uni.add(str(p))
 return sorted(uni)
def stage(where):
 assert not where.exists()
 targets=exports()
 for rel in targets:
  src=Path(rel);assert not src.is_absolute()and '..'not in src.parts
  assert src.is_file()and not src.is_symlink(),rel
  raw=src.read_bytes()
  assert not re.search(rb'/(?:Users|home|var/folders)/|(?:access_token|api_key|private_key|[?&]token)=',raw),rel
  dst=where/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dst)
  assert digest(dst)==digest(src)
  if rel in ('metadata/priority/1422.json','metadata/priority/2529.json','metadata/priority/3444.json'):
   assert rel not in load('pre296/lock.json')['inputs'] and rel not in load('singles/allocation.json')['inputs']
   q=load(src);q['html_terms']=[v for v in q['html_terms']if re.fullmatch(r'(Community Planet Candidates|CTOIs) [0-9]+',v)]
   q.pop('arxiv_message',None)
   dst.write_text(json.dumps(q,indent=1)+'\n')
 manifest=where/'MANIFEST.sha256';manifest.write_text(''.join(digest(where/n)+'  '+n+'\n'for n in targets))
 print(len(targets),sum((where/p).stat().st_size for p in targets),digest(manifest))
if __name__=='__main__':stage(Path(sys.argv[1]if len(sys.argv)>1 else'portable'))
