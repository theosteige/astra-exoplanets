"""Static prior-report audit for isolated UCD directions. No upload or measurement-file access."""
from uf_catalog import *
import prior_art,zipfile,subprocess,bisect
def catalogues():
    base=Path('../refs');repo=Path('../ffi/repository')
    for f in [H/'ref/nasa_toi.dat',H/'ref/exo_toi.dat',H/'ref/exo_ctoi.dat',H/'ref/eumemic_candidates_allsky.csv',H/'results/known.csv',H/'results/ps_compact.csv',*sorted(base.glob('*.md')),*sorted(base.glob('*_tree.txt')),*sorted((base/'lastovka').glob('*_table.txt')),*sorted(repo.glob('*records.zip')),Path('h_exoplanets_zenodo.zip')]:
        if not f.exists():raise FileNotFoundError(f.name)
        if f.parent==repo:
            d=json.loads(f.with_suffix('.meta.json').read_bytes())
            if dig(f)!=d['sha256']or d.get('missing'):raise ValueError('catalogue')
        if f.name.startswith('h_exoplanets')and dig(f)!=json.loads(Path('latecool/public.json').read_bytes())['zenodo']['sha256']:raise ValueError('H Company')
        yield f

def members(f):
    if f.suffix!='.zip':yield f.name,f.read_bytes();return
    with zipfile.ZipFile(f)as z:
        for n in z.namelist():
            if n.lower().endswith(('.md','.json','.csv','.txt','.py','.ipynb','.yaml','.yml','.toml','.js','.ts','.astro','.html','.tsx','.tex','.jsonl','.rst','.dat','.table','.tbl')):
                yield n,n.encode()+b'\n'+z.read(n)

def report(rows,extra=None):
    keys={x['tic']:[x['tm'],x['source_id'],x['tic']]for x in rows}
    if extra:
        for k in keys:keys[k]+=extra[k]
    tags=defaultdict(set)
    for k,items in keys.items():
        for u in items:tags[u.encode()].add(k)
    hits={k:[]for k in keys}
    r=['rg','--no-config','--threads','1','--no-line-number','--no-filename','--text','--byte-offset','-o','-F']
    for x in tags:r+=['-e',x.decode()]
    files=[]
    for f in catalogues():
        text=bytearray();names=[];offset=[]
        for n,b in members(f):
            names.append(n);offset.append(len(text));text.extend(b+b'\n')
        files.append(dict(name=f.name,n=len(names),sha256=dig(f)))
        answer=subprocess.run(r+['-'],input=text,stdout=subprocess.PIPE)
        if answer.returncode not in (0,1):answer.check_returncode()
        for s in answer.stdout.splitlines():
            i,k=s.split(b':',1);i=int(i);j=i+len(k)
            if text[i:j]!=k:raise ValueError('pattern')
            if (i and 48<=text[i-1]<=57)or 48<=text[j]<=57:continue
            for tic in tags[k]:
                item=[f.name,names[bisect.bisect_right(offset,i)-1],k.decode()]
                if item not in hits[tic]:hits[tic].append(item)
    mask=Path('../ffi2/metadata/prior_mask.npz')
    if dig(mask)!=json.loads(mask.with_suffix('.json').read_bytes())['sha256']:raise ValueError('TIC sources')
    with np.load(mask,allow_pickle=False)as z:
        for k in ('two','known'):
            block=set(z[k].tolist())
            for id in hits:
                if int(id)in block:hits[id].append(['catalogue-mask',k,id])
    return dict(sources=files,terms=keys,hits=hits,mask=dig(mask))

def main():
    if (Q/'allocation.json').exists():raise ValueError('sealed')
    r=[x for x in read(Q/'candidates.csv')if not x['veto']]
    if not r:raise ValueError('none')
    p=Q/'claims.json'
    if p.exists():z=json.loads(p.read_bytes())
    else:z=report(r);jwrite(p,z)
    print('claims',len(z['sources']),[(k,v)for k,v in z['hits'].items()if v],flush=True)
    prior_art.root=Q/'public';review=[]
    for t in r:
        tic=t['tic']
        if z['hits'][tic]:continue
        try:
            prior_art.check(int(tic),'2MASS J'+t['tm'])
            path=prior_art.root/tic
            d=json.loads((path/'metadata.json').read_bytes())
            match=t['source_id']in d['names']and t['tm']in d['names']
            if not match:print('identity',tic,d['names'],flush=True)
            review.append(dict(rank=t['rank'],tic=tic,source_id=t['source_id'],matched=match,identifiers=d['names'],
                    labels='|'.join(d['tags']),planets=len(d['planet_parameters']),files=len(d['uploaded_files']),toi=d['sections'].get('tois',0),ctoi=d['sections'].get('ctois',0)))
        except Exception as e:print('unavailable',tic,type(e).__name__,flush=True)
        time.sleep(1.2)
    if review:write(Q/'review.csv',review)
if __name__=='__main__':main()
