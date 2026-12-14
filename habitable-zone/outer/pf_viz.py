"""Bibliographic scope and VizieR table descriptions. No velocity records."""
from pf_inventory import *
def run():
    d=F/'catalogs.jsonl'
    seen={z['id']for z in map(json.loads,d.read_text().splitlines())if z.get('status')==200}if d.exists()else set()
    ids=['J/ApJS/250/29','J/ApJS/256/33','J/ApJS/242/25']+sorted({bib(r)for r in read(F/'pfs_refs.csv.gz')if len(bib(r))==19 and 'arXiv'not in bib(r)and bib(r)!='2019ApJS..242...25F'})
    for k in ids:
        if k in seen:continue
        m,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-2',{'-source':k},22)
        if m.get('status')==429:raise RuntimeError('rate limit')
        z=table_rows(b)
        with d.open('a')as f:f.write(json.dumps(dict(m,id=k,tables=z),sort_keys=True)+'\n')
        print(k,[(x['path'],x['n'],x['description'][:65])for x in z][:8],flush=True)
        time.sleep(1.25)
if __name__=='__main__':run()
