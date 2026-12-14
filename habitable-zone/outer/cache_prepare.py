"""Assemble a portable audit. Verify original caches before taking two public samples."""
import platform
from cache_replay import *
import astropy,numpy,requests
FOLDER=ROOT/'cache_release'
def save(name,b):
    q=FOLDER/name;q.parent.mkdir(parents=True,exist_ok=True)
    require(q.resolve()==q and q.is_relative_to(FOLDER),'location')
    if q.exists():require(q.read_bytes()==b,'do not overwrite '+str(name))
    else:q.write_bytes(b)
def put(name,d):save(name,(json.dumps(d,sort_keys=True,indent=2)+'\n').encode())
def pack():
    require(not (FOLDER/'cache_manifest.json').exists(),'frozen')
    for f in ('cache_review.csv.gz','cache_review.py','cache_prepare.py','cache_replay.py','CACHE.md'):
        save(f,read_bytes(ROOT,f))
    for plan in list(DIRS)+list(TESTS):save('plans/'+plan+'.gz',gzip.compress(read_bytes(ROOT,plan),mtime=0))
    water=read_bytes(ROOT,'cache_review.csv.gz');require(sha(water)==INVENTORY,'inventory')
    rc={r['relative']:base64.b64encode(read_bytes(ROOT,r['relative'][:-4]+'.json')).decode('ascii')for r in rows(gzip.decompress(water))}
    save('receipts.json.gz',gzip.compress(json.dumps(rc,sort_keys=True,separators=(',',':')).encode(),mtime=0))
    data,b=inputs(FOLDER);idx={r['relative']:r for r in data}
    prev=live(ROOT,data,b,True);print(prev,flush=True)
    proof=FOLDER/'proof.json'
    if not proof.exists():
        trial=[]
        for name in PROVE:
            arr,r=retrieve(idx[name],b[name]);require(arr==read_bytes(ROOT,name),'nonidentical')
            print(r,flush=True);trial.append(r)
        put('proof.json',dict(tests=trial,utc=now(),live=prev,python=platform.python_version(),numpy=numpy.__version__,astropy=astropy.__version__,requests=requests.__version__))
    else:require(json.loads(proof.read_bytes())['live']==prev,'earlier state')
    files={str(p.relative_to(FOLDER)):sha(p.read_bytes())for p in sorted(FOLDER.rglob('*'))if p.is_file()and '__pycache__'not in p.parts}
    require(len(files)==13,'unexpected package files')
    put('cache_manifest.json',dict(utc=now(),files=files,inventory=INVENTORY,eligible=3548,protected=13,values='Discovery-only TESS 2-minute arrays. Preserve all receipts, 13 protected examples, all test visits and everything outside the hash-verified eligibility list.'))
    validate(FOLDER);print('cache_manifest.json',sha((FOLDER/'cache_manifest.json').read_bytes()),len(files),sum((FOLDER/f).stat().st_size for f in files))
if __name__=='__main__':pack()
