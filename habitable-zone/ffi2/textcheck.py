"""Search raw prior corpora for identifiers and preserve context for manual review."""
from geography import *
import zipfile,sys
def run(terms):
    terms=[t.encode().lower()for t in sorted(set(terms))if t]
    hits=[]
    def one(n,b):
        low=b.lower()
        for q in terms:
            i=low.find(q)
            if i>=0:hits.append((n,q.decode(),b[max(i-68,0):i+len(q)+83].decode(errors='replace')))
    prior=read('metadata/prior_mask.json')['inputs'];used={}
    for file,m in prior.items():
        f=Path(file)
        if f.suffix not in ['.zip','.md','.txt','.dat']:continue
        digest=sha(f);assert digest==m['sha256']
        if f.suffix=='.zip':
            with zipfile.ZipFile(f)as z:
                names=[n for n in z.namelist()if n.lower().endswith(('.md','.json','.csv','.txt','.py','.ipynb','.yaml','.yml','.toml','.js','.ts','.astro','.html','.tsx','.tex','.jsonl','.rst','.dat','.table','.tbl'))]
                assert len(names)==m['rows_or_members']
                for n in names:one(n,z.read(n))
        else:one(str(f),f.read_bytes())
        used[file]=digest
    return dict(utc=utc(),files=used,terms=[q.decode()for q in terms],hits=hits)
if __name__=='__main__':
    if len(sys.argv)==1:
        terms=[]
        for q in csv.DictReader(open('metadata/prior_metadata_hits.csv')):terms.extend([q['source_id'],q['name_2mass']])
        j=run(terms)
        Path('metadata/prior_preselection_context.json').write_text(json.dumps(j,indent=1)+'\n')
        print('hits',len(j['hits']))
        for a,b,c in j['hits'][:20]:print(a.split('/')[-1],b,c[:144].replace('\n',' '))
    else:print(json.dumps(run(sys.argv[1:]),indent=1))
