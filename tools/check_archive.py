"""Inspect the tracked archive without printing file contents or credentials."""
import hashlib, json, re, subprocess,sys
from pathlib import Path

def paths():
    raw=subprocess.check_output(['git','ls-files','--cached','-z'])
    return [Path(p.decode())for p in raw.strip(b'\0').split(b'\0')if p]
def scan():
    rules={
      'private key':rb'-----BEGIN (?:\w+ )?PRIVATE KEY-----',
      'credential':rb'(?:gh[pousr]_[0-9A-Za-z]{28,}|github_pat_[0-9A-Za-z_]{38,}|AKIA[A-Z0-9]{16}|(?<![A-Za-z0-9])sk-(?:proj-)?[a-zA-Z0-9_-]{35,})',
      'embedded URL credential':rb'https?://[a-zA-Z0-9_]+:[^/\s]{10,}@',
      'absolute user path':rb'(?:/Users/|/home/)[a-zA-Z0-9_.-]{2,}/',
      'bearer':rb'(?i)authorization[": ]{1,8}bearer [A-Za-z0-9_=-]{10,}',
      'signed link':rb'(?i)[?&](?:signature|x-amz-signature|access_token|api_key)=[A-Za-z0-9_=-]{14,}',
    }
    rules={k:re.compile(v) for k,v in rules.items()}
    n=size=0;issues=[]
    for p in paths():
        if p.is_symlink()or not p.is_file() or p.stat().st_size>42*2**20:
            issues.append((str(p),'missing, large, or symbolic link'));continue
        n+=1
        if p.suffix.lower() in ('.fits','.fz','.pem','.key','.p12','.env','.so','.dll','.h5','.dylib','.pyc','.part','.partial','.tmp') or set(p.parts)&{'.deps','.venv','.validation','__pycache__'}:
            issues.append((str(p),'excluded file type'))
        buf=p.read_bytes();size+=len(buf)
        if p.suffix=='.json' and rules['absolute user path'].search(buf):
            buf=subprocess.check_output(['git','show',':'+str(p)])
        for label,rx in rules.items():
            if rx.search(buf):issues.append((str(p),label))
    print(f'{n} files, {size/2**20:.1f} MiB in working tree, {len(issues)} flags')
    for f,flag in issues[:25]:print(flag,f)
    if issues:raise SystemExit(1)
def inventory():
    from collections import Counter
    bydir=Counter();size=Counter();tracked=set(paths())
    for root in ('data','ref','results'):
        for p in Path(root).rglob('*'):
            if p in tracked or p.is_symlink() or not p.is_file() or p.suffix in ('.tmp','.part','.partial'):continue
            k='/'.join(p.parts[:min(len(p.parts)-1,2)])
            bydir[k]+=1;size[k]+=p.stat().st_size
    target=Path('provenance/cache-inventory.csv')
    target.write_text('local_tree,files_at_snapshot,bytes_at_snapshot\n'+''.join(f'{k},{v},{size[k]}\n'for k,v in sorted(bydir.items())))
if __name__=='__main__':
    if '--inventory'in sys.argv:inventory()
    scan()
