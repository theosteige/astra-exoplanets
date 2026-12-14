"""Assemble the portable release in an empty destination from the project originals."""
from replay import *
def build(dst):
 assert not dst.exists()
 figures()
 names=set(CORE+SEAL+PROOFS+outputs()+['recreate.py','replay.py','bundle.py','requirements.txt','STATUS.md'])
 if BONUS:
  names.update('PROTOCOL.md community-all.json ir/catalog.json prior_batch/summary.json prior_batch/zenodo_complete.json scan/9269042.json quality.py check_layout.py layout/initial/pilot.py'.split())
  for pattern in ['layout/**/*.json','forecast/*/*','tests/*/*.json','prior/*/screen.json','prior/*/gaia.json','prior/*/near.json','prior/*/*.meta.json','stress/*.json']:
   names.update(str(p.relative_to(BASE))for p in BASE.glob(pattern)if p.is_file())
  for k in TRIALS:names.update(load(BASE/f'forecast/{k}/lock.json')['inputs'])
 dst.mkdir(parents=True)
 copyset(dst,names)
 with zipfile.ZipFile(dst/'released_arrays.zip','w',compression=zipfile.ZIP_STORED,allowZip64=False) as z:
  for n in products():
   z.writestr(zipfile.ZipInfo(n,date_time=(2026,12,14,0,0,0)),(BASE/n).read_bytes())
 for name in names:
  u=(dst/name).read_bytes()
  if name.endswith('.gz'):u=gzip.decompress(u)
  for tag in ['Users','private/var','Volumes','home']:assert ('/'+tag+'/').encode() not in u,(name,tag)
 names.add('released_arrays.zip')
 m=dst/'MANIFEST.sha256'
 m.write_text(''.join(digest(dst/n)+'  '+n+'\n' for n in sorted(names)))
 print('Manifest',digest(m),len(names),sum(p.stat().st_size for p in dst.rglob('*')if p.is_file()),flush=True)
if __name__=='__main__':
 build(Path(sys.argv[1])if len(sys.argv)>1 else BASE/'portable')
