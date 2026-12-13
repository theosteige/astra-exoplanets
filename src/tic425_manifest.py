"""Write a SHA-256 manifest for the release from the repository or a local proof copy."""
from pathlib import Path
import argparse,hashlib,subprocess
def digest(base,partial=False):
    files=[]
    for f in sorted(base.rglob('*')):
        if f.is_symlink(): raise ValueError(f)
        if not f.is_file()or '__pycache__'in f.parts: continue
        path=f.relative_to(base).as_posix()
        if path in ('SHA256SUMS','proof.pdf') or f.name=='.DS_Store':continue
        if '\n'in path or '  'in path:raise ValueError(path)
        files.append((path,hashlib.sha256(f.read_bytes()).hexdigest()))
    if not partial:
        for rel in ['README.md','TOI-2215.pdf','community/ExoFOP-summary.md','validation/summary.csv']:
            if rel not in dict(files):raise FileNotFoundError(rel)
        staged=set(subprocess.check_output(['git','ls-files','-z','--','.'],cwd=base).decode().split('\0'))-{'','SHA256SUMS'}
        if staged!=set(dict(files)):raise ValueError('Index and directory differ '+str(staged^set(dict(files))))
    (base/'SHA256SUMS').write_text(''.join(h+'  '+name+'\n'for name,h in files))
    print(len(files),'file digests')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--proof-copy',type=Path)
    a=p.parse_args()
    digest(a.proof_copy or Path('release/TOI-2215'),partial=a.proof_copy is not None)
