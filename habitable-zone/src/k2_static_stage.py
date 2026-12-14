"""Pre-test identity and catalogue search. Does not open uploaded science data."""
from public_records import R,lookup,arxiv,Path,sys,json,stamp,gzip,re,hashlib,fetch,urlencode
import astrometric_field as af
from catalog_audit import audit,query,ROOT,sha
from datacite_match import series
from whole_records import search
from bs4 import BeautifulSoup
def run(epic,tic,gid,tm):
    label='epic'+epic
    base=ROOT/'reports'/label
    base.mkdir(exist_ok=True,parents=True)
    lookup(int(tic));f=R/tic
    ex=json.loads((f/'exofop.json').read_bytes())
    aliases=ex['basic_info']['star_names']
    assert gid in aliases and tm in aliases and str(ex['basic_info']['tic_id'])==tic
    coords=ex['coordinates']
    ra=float(coords['ra']);dec=float(coords['dec'])
    ids=[epic,tic,tm,gid]+[w for w in re.findall(r'\bJ?(\d{8,}(?:\.\d+)?(?:[+\-]\d{6,7}(?:\.\d+)?)?)',aliases)if w not in (epic,tic,tm,gid) and len(w)>10]
    ids=list(dict.fromkeys(ids))
    print('IDs',ids,flush=True)
    h=gzip.decompress((f/'exofop.html.gz').read_bytes())
    soup=BeautifulSoup(h,'html.parser')
    lines=[s for s in soup.stripped_strings if re.search(r'(?:\b(?:[Cc]?TOI|CTOI|candidate|transit|eclips[a-z]+|planet|tag)\b|ephemer)',s,re.I)]
    p=dict(utc=stamp(),identities=ids,coordinates=coords,aliases=aliases,
       files=ex.get('files',[]),community={k:x for k,x in ex.items()if any(q in k.lower()for q in ['note','tag','comment','planet_parameters','observing','tois'])},
       html_snippets=[s[:750]for s in lines[:125]],hashes={p.name:sha(p)for p in f.glob('*')if p.is_file()})
    (base/'exofop_audit.json').write_text(json.dumps(p,indent=2)+'\n')
    for fn,args in [(series,([(label,ids)],True)),(search,(label,ids)),(audit,({**query([int(tic)]),**{t.encode():int(tic)for t in ids}},label)),(arxiv,(tic,ids[:4])),(af.nearby,(epic,ra,dec))]:
        try:fn(*args)
        except Exception as e:print('failed',fn.__name__,repr(e)[:250],flush=True)
    if (f/'arxiv.json').exists():(base/'arxiv.json').write_bytes((f/'arxiv.json').read_bytes())
    u='https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?'+urlencode({'locstr':f'{ra} {dec} equ J2000'})
    fetch(Path('refs/gaia_fields')/epic/'dust.xml',u)
if __name__=='__main__':run(*sys.argv[1:])
