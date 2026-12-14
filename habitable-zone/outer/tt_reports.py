"""Read claim-only reports and flag stars by TIC and TOI before timing fits."""
from tt_rank import *
import requests,tarfile,zipfile,re
from datetime import datetime,timezone
def run():
    if (V/'lock.json').exists():raise FileExistsError('frozen')
    items=read(V/'objects.csv');tics={x['tic']for x in items}
    names={q[1]:r['tic'] for r in items if(q:=re.match(r'TOI-(\d+)',r['name']))}
    tag=re.compile(r'(?<!\d)(?:'+'|'.join(sorted(tics))+r')(?!\d)|TOI[ _-]?(\d+)(?!\d)',re.I)
    def check(path,bytestr):
        text=bytestr.decode('utf-8',errors='ignore');ts={names[m[1]]if m[1] else m[0]for m in tag.finditer(text)if not m[1]or m[1]in names}
        for t in sorted(ts):
            matches.append(dict(tic=t,path=path,sha256=hashlib.sha256(bytestr).hexdigest(),timing_mentions=len(re.findall('TTV|time variations?|timing variations?',text,re.I))))
    matches=[];details={}
    for tree in ['exo_tree.txt','sky_tree.txt']:
        p=Path('../refs')/tree;url,*files=p.read_text().splitlines();u,r=url.split('/')[4:6];v=url.split('/')[-1]
        required={f for f in files if f.endswith(('.md','.json'))};n=len(required)
        archive=f'https://codeload.github.com/{u}/{r}/tar.gz/{v}'
        print('search',r,n,flush=True)
        with requests.get(archive,stream=True,timeout=(12,75))as resp:
            resp.raise_for_status()
            with tarfile.open(fileobj=resp.raw,mode='r|gz')as tf:
                for entry in tf:
                    f=entry.name.partition('/')[2]
                    if not entry.isfile()or f not in required:continue
                    assert entry.size<=16_000_000
                    check(r+'/'+f,tf.extractfile(entry).read());required.remove(f)
        assert not required
        details[r]=dict(tree_sha256=sha(p),archive=archive,files=n)
    z=Path('h_exoplanets_zenodo.zip');meta=json.load(open('h_meta.json'))
    assert str(meta['id'])=='24033274'and any('md5:'+hashlib.md5(z.read_bytes()).hexdigest()==f['checksum']for f in meta['files'])
    with zipfile.ZipFile(z)as h:
        names0=[f for f in h.namelist()if f.endswith(('.md','.json','.txt','.csv','.py'))]
        for name in names0:check('zenodo/'+name,h.read(name))
    details['H Company']=dict(zenodo=24033274,archive_sha256=sha(z),files=len(names0))
    rec=dict(meta=details,queries=len(tics),hits=matches,checked=datetime.now(timezone.utc).isoformat())
    (V/'reports.json').write_text(json.dumps(rec,sort_keys=True,indent=2)+'\n')
    print('total',len(matches),len({x['tic']for x in matches}),Counter(x['path'].split('/')[0]for x in matches))
if __name__=='__main__':run()
