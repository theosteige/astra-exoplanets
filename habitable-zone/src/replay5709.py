"""Check the original public-file digests, then replay the ground, RV and upload checks."""
from external5709 import *
import subprocess
def replay(redownload):
    check()
    expected=json.loads((OUT/'downloads.json').read_bytes())
    for file,meta in expected.items():
        if file.startswith('arxiv_') or file.endswith('.html.gz'):continue
        p=REF/file
        if not p.exists() and redownload:
            fetch(p,meta['url'])
            time.sleep(1.15)
        if not p.exists():raise FileNotFoundError(str(p)+' (use --retrieve for remote inputs)')
        b=gzip.decompress(p.read_bytes()) if file.endswith('.gz')else p.read_bytes()
        if hashlib.sha256(b).hexdigest()!=meta['sha256']:
            raise RuntimeError('Archived bytes have changed for '+file+'. Reassess public inputs before comparing results.')
    for name in ['test5709','files5709']:
        subprocess.run([sys.executable,str(ROOT/'src'/(name+'.py'))],check=True)
if __name__=='__main__':replay('--retrieve'in sys.argv)
