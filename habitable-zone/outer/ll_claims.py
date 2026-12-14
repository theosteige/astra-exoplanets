"""Static LHS 3154 public metadata. Never open links to photometry, spectra or exposure files."""
from nv_base import *
import prior_art,zipfile,tarfile
L=Path('latecool')
PAT=re.compile(r'(?<![0-9])(?:24108819|1380293091823646720|16063390[+ _-]4054216)(?![0-9])|\bLHS[ _-]?3154\b',re.I)
def reports(tag):
    f=Path('../refs')/tag;u,*paths=f.read_text().splitlines();user,repo=u.split('/')[4:6];rev=u.split('/')[-1]
    if (user,repo)not in [('colindm','exofinder'),('macrogrants','skydex')]or not re.fullmatch('[0-9a-f]{40}',rev):raise ValueError('repository')
    url=f'https://codeload.github.com/{user}/{repo}/tar.gz/{rev}';hh=hashlib.sha256()
    expect={s for s in paths if s.endswith(('.md','.json'))};original=len(expect);near=[]
    with requests.get(url,timeout=(16,65),stream=True)as resp:
        resp.raise_for_status()
        with tarfile.open(fileobj=resp.raw,mode='r|gz')as tf:
            for p in tf:
                path=p.name.partition('/')[2]
                if not p.isfile()or path not in expect:continue
                if p.size>16_000_000:raise ValueError('size')
                b=tf.extractfile(p).read();hh.update(path.encode());hh.update(sha(b).encode());expect.remove(path)
                m=PAT.findall(b.decode(errors='ignore'))
                if m:near.append(dict(path=path,sha256=sha(b),names=sorted(set(m))))
    return dict(url=url,inventory=dig(f),expected=original,missed=len(expect),hashed=hh.hexdigest(),matches=near)
def run():
    L.mkdir(exist_ok=True)
    if (L/'allocation.json').exists():raise FileExistsError('sealed')
    dest=L/'public.json'
    if dest.exists():raise FileExistsError('prior metadata')
    meta=dict(utc=now())
    prior_art.root=L/'public'
    try:
        prior_art.check(24108819,'LHS 3154')
        obj=json.loads((prior_art.root/'24108819/metadata.json').read_bytes())
        meta['fop']=dict(source=obj['exofop'],sha256=obj['sha256'],identifiers=obj['names'],rows=obj['sections'],periods=sorted(set(t.get('per','')for t in obj['planet_parameters'])),files=len(obj['uploaded_files']),labels=len(obj['tags']))
    except Exception as e:meta['fop']=dict(error=type(e).__name__)
    print('ExoFOP',meta['fop'].get('periods'),meta['fop'].get('files'),meta['fop'].get('labels'),flush=True)
    source=Path('h_exoplanets_zenodo.zip');m=json.loads(Path('h_meta.json').read_bytes())
    if str(m['id'])!='24033274'or not any(x['key']==source.name[2:]and 'md5:'+hashlib.md5(source.read_bytes()).hexdigest()==x['checksum']for x in m['files']):raise ValueError('Zenodo')
    with zipfile.ZipFile(source)as archive:
        paths=[x for x in archive.namelist()if x.endswith(('.md','.json','.txt','.csv','.py'))]
        hits=[x for x in paths if PAT.search(archive.read(x).decode(errors='ignore'))]
    meta['zenodo']=dict(id='24033274',sha256=dig(source),searched=len(paths),hits=hits);print('Zenodo',len(paths),len(hits),flush=True)
    for tag in ['exo_tree.txt','sky_tree.txt']:
        try:meta[tag]=reports(tag)
        except Exception as e:meta[tag]=dict(error=type(e).__name__)
        print(tag,meta[tag].get('expected'),meta[tag].get('missed'),len(meta[tag].get('matches',[])),meta[tag].get('error'),flush=True)
    jwrite(dest,meta)
if __name__=='__main__':run()
