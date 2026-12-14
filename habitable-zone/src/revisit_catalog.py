"""Screen the TESS revisit list without fetching any photometry."""
from revisit_inventory import *
from collections import defaultdict, Counter
import re,io,csv,zipfile
import catalog_audit
import datetime
def prefilter():
    t=pd.read_csv(AUDIT/'assessment.csv.gz')
    t=t[(t.guard>=300)&~t.prior_ffi&(t.navail>0)].copy()
    assert len(t.tic.unique())==len(t)
    print(len(t))
    matches=defaultdict(list)
    terms=defaultdict(list)
    numeric=defaultdict(list)
    for x in t.itertuples():
        for k in ('tic','name_2mass','source_id'):
            u=str(getattr(x,k)).strip()
            if k!='name_2mass':numeric[u.encode()].append(x.tic)
            elif len(u)>=10:terms[u.encode()].append(x.tic)
    mult=re.compile(rb'(?<![0-9])(?:[0-9]{8}[+-][0-9]{7}|[0-9]{5,23})(?![0-9])')
    meta={}
    hits=[]
    def handle(group,fn,b):
        present=set()
        for m in mult.finditer(b):
            token=m.group()
            u=(terms.get(token,[])or numeric.get(token.lstrip(b'0'),[]))
            if not u:continue
            for tic in u:
                if tic in present:continue
                present.add(tic)
                hits.append(dict(tic=tic,store=group,file=fn,alias=token.decode(),
                    excerpt=' '.join(b[max(0,m.start()-25):m.end()+25].decode(errors='replace').split())))
                matches[tic].append(group)
    for key in ('nasa_ps','nasa_toi','exo_toi','exo_ctoi','k2','lastovka_candidate','lastovka_tce'):
        if key.startswith('lastovka'):
            f=Path('refs/lastovka')/(key.split('_')[-1]+'_table.txt')
            rec=json.loads(f.with_suffix('.txt.meta').read_bytes())
        else:
            f=OLD/'ref'/(key+'.dat')
            rec=json.loads(f.with_suffix('.json').read_bytes())
        assert rec['sha256']==dig(f)
        meta[key]=dict(url=rec['url'],sha256=dig(f))
        if key in ('nasa_ps','nasa_toi','exo_toi','exo_ctoi'):
            column={'nasa_ps':'tic_id','nasa_toi':'tid','exo_toi':'TIC ID','exo_ctoi':'TIC ID'}[key]
            for z in csv.DictReader(io.StringIO(f.read_bytes().decode())):
                k=z[column].strip().replace('TIC ','').encode()
                for tic in numeric.get(k,[]):
                    hits.append(dict(tic=tic,store=key,file=f.name,alias=k.decode(),excerpt=' '.join(str(z[j]) for j in ['pl_name','toi','CTOI','TOI','Period (days)','pl_orbper'] if j in z)))
                    matches[tic].append(key)
        else:handle(key,f.name,f.read_bytes())
        print(key,len(hits),flush=True)
    for key in ['H','sky','exo']:
        if key=='H':
            p=Path('outer/h_exoplanets_zenodo.zip')
            meta[key]=dict(url='https://doi.org/10.5281/zenodo.24033274',sha256=dig(p))
        else:
            p=Path('ffi/repository')/(key+'_records.zip')
            r=json.loads(p.with_suffix('.meta.json').read_bytes())
            assert r['sha256']==dig(p)
            meta[key]=dict(url=r['url'],sha256=r['sha256'])
        with zipfile.ZipFile(p) as z:
            n=0
            for q in z.infolist():
                if q.is_dir()or not q.filename.lower().endswith(('.json','.csv','.txt','.md','.ipynb','.html','.yaml','.py','.tex','.tsv','.bib','.rst')):continue
                handle(key,q.filename,q.filename.encode()+b'\n'+z.read(q));n+=1
        meta[key]['n_files']=n
        print(key,n,len(hits),flush=True)
    print(Counter(r['store']for r in hits))
    log=HERE/'catalogue.json'
    if log.exists():raise RuntimeError('existing catalogue')
    log.write_text(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),n=len(t),corpora=meta,
      method='TIC field in NASA/ExoFOP tables. Exact numeric tokens and compact 2MASS for other corpora. A digit sequence can be a coincidental match. Markdown findings subset for Skydex. Follow up with all aliases and the raw ExoFOP target for any promoted period.',
      hits=hits),indent=1)+'\n')
if __name__=='__main__':prefilter()
