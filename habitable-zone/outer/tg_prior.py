"""Search signed public reports for direct aliases of Teegarden's Star.
Only public text and claim metadata are examined. No measurement files opened.
"""
from tg_meta import *
from datetime import datetime,timezone
import re,tarfile,requests,collections,zipfile,io,csv
pattern=re.compile(r"(?<!\d)(?:257870150|35227046884571776|35226776302030976|02530084[+ _-]1652532)(?!\d)|Teegarden|J0253[0-9]*[+ _-]165[2]?|SO[ _-]?0253[+ _-]1652",re.I)
hashbytes=lambda b:hashlib.sha256(b).hexdigest()
def names(q):
    f=Path('../refs')/q
    assert hashbytes(f.read_bytes())==json.loads(Path('mearth/catalog_refs.json').read_bytes())[q]
    url,*keys=f.read_text().splitlines()
    u,r=url.split('/')[4:6];v=url.split('/')[-1]
    targets=[k for k in keys if k.endswith(('.json','.md'))]
    return u,r,v,targets
def scan(q):
    user,repo,sha,targets=names(q);required=set(targets)
    url=f'https://codeload.github.com/{user}/{repo}/tar.gz/{sha}'
    found=[];known=0;dig=hashlib.sha256()
    with requests.get(url,timeout=(10,75),stream=True)as r:
        r.raise_for_status()
        with tarfile.open(fileobj=r.raw,mode='r|gz')as tf:
            for p in tf:
                if not p.isfile():continue
                path=p.name.partition('/')[2]
                if path not in required:continue
                if p.size>16_000_000:raise ValueError('unexpected large text')
                b=tf.extractfile(p).read();known+=1
                dig.update(path.encode());dig.update(hashbytes(b).encode())
                required.remove(path)
                x=pattern.findall(b.decode('utf8',errors='ignore'))
                if x:found.append(dict(path=path,sha256=hashbytes(b),names=sorted(set(x))))
    if required:raise ValueError(('incomplete',len(required)))
    return dict(source=url,files=known,digest=dig.hexdigest(),hits=found)
def other():
    m=json.loads(Path('h_meta.json').read_text());assert str(m['id'])=='24033274'
    p=Path('h_exoplanets_zenodo.zip')
    assert any(f['key']==p.name[2:]and 'md5:'+hashlib.md5(p.read_bytes()).hexdigest()==f['checksum']for f in m['files'])
    with zipfile.ZipFile(p)as z:
        names=[q for q in z.namelist()if q.endswith(('.md','.json','.txt','.csv','.py'))]
        hits=[q for q in names if pattern.search(z.read(q).decode('utf8',errors='ignore'))]
    fop=Path('mearth/metadata/257870150/exofop.json')
    row=next(r for r in json.load(gzip.open('mt/public.json.gz'))if str(r['tic'])=='257870150')
    assert hashbytes(fop.read_bytes())==row['sha256']
    return {'zenodo':dict(id=m['id'],sha256=hashbytes(p.read_bytes()),files=len(names),hits=hits),'fop':row}
def main():
    f=OUT/'claims.json'
    r=json.loads(f.read_bytes())if f.exists()else other()
    for q in ['exo_tree.txt','sky_tree.txt']:
        if q in r:continue
        try:
            r[q]=scan(q)
            print(q,r[q]['files'],r[q]['hits'][:3],flush=True)
        except Exception as e:print(q,type(e).__name__,str(e)[:130],flush=True)
        r['checked_utc']=datetime.now(timezone.utc).isoformat()
        f.write_text(json.dumps(r,indent=2,sort_keys=True)+'\n')
    print('H',r['zenodo'],flush=True)
if __name__=='__main__':main()
