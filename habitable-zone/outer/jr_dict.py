"""Fetch only VizieR field-selection pages, for possible disjoint uses in the M dwarf pilot."""
from jr_shortlist import *
from bs4 import BeautifulSoup
def query():
    f=J/'dictionary.jsonl';g=J/'dictionary.csv'
    if (J/'time_lock.json').exists()or g.exists():raise ValueError('locked')
    wanted={'J/A+A/705/A243','J/A+A/700/A222','J/A+A/674/A110','J/A+A/678/A207','J/A+A/673/A69','J/A+A/683/A166'}
    paths=[r['path']for r in read(J/'catalogs.csv')if r['catalog']in wanted and (int(r['rv'])or 'A243' in r['path']or 'A222'in r['path'])and int(r['n'])>29]
    paths+=['J/A+A/700/A227/tablea2','J/A+A/689/A132/tablec1','J/A+A/689/A132/tablec4','J/A+A/700/A216/rv']
    assert all(k in set(priors())|{r['path']for r in read(J/'catalogs.csv')}for k in paths)
    known={x['path']for x in map(json.loads,f.read_text().splitlines())}if f.exists()else set()
    for path in paths:
        if path in known:continue
        m,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-3',{'-source':path},35);fields=[]
        if m.get('status')in (403,429):raise RuntimeError('cooldown')
        if m.get('status')==200:
            dom=BeautifulSoup(b,'html.parser')
            for it in dom.select('input[name="-out"]'):
                tag=it.get('value','');r=it.find_parent('tr')
                if r is None:continue
                hint=' '.join(r.get_text(' ',strip=True).split())
                fields.append(dict(path=path,key=tag,text=hint[:265]))
        with f.open('a')as h:h.write(json.dumps(dict(m,path=path,fields=fields),sort_keys=True)+'\n')
        print(path,m.get('status'),len(fields),' '.join(x['key']for x in fields)[:100],flush=True)
        time.sleep(1.9)
    entries=[r for x in map(json.loads,f.read_text().splitlines())for r in x['fields']]
    if entries:write(g,entries)
if __name__=='__main__':query()
