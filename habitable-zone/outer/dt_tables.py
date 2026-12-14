"""Publication-level counts and dictionaries only, no per-exposure records."""
from dt_static import *
import xm_counts
from bs4 import BeautifulSoup
def fields(path):
    m,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-3',{'-source':path},35);out=[]
    if m.get('status')in (403,429):raise RuntimeError('cooldown')
    if m.get('status')==200:
        dom=BeautifulSoup(b,'html.parser')
        for it in dom.select('input[name="-out"]'):
            tr=it.find_parent('tr')
            if tr is not None:out.append(dict(path=path,key=it.get('value',''),text=' '.join(tr.get_text(' ',strip=True).split())[:260]))
    return dict(m,path=path,fields=out)
def run():
    if (U/'time_lock.json').exists():raise ValueError('sealed')
    if not (U/'catalogs.csv').exists():
        xm_counts.XM=U;xm_counts.query('catalogs',['J/AJ/167/289','J/A+A/672/A52','J/MNRAS/525/2015','J/A+A/684/A9','J/A+A/621/A126','J/ApJ/821/93'])
    if sys.argv[1]=='fields':
        f=U/'fields.jsonl';p=U/'dictionary.csv'
        seen={r['path']for r in map(json.loads,f.read_text().splitlines())}if f.exists()else set()
        names=set(r['path']for r in read(U/'catalogs.csv'))
        for name in sys.argv[2:]:
            if name not in names:raise ValueError('name')
            if name in seen:continue
            z=fields(name)
            with f.open('a')as h:h.write(json.dumps(z,sort_keys=True)+'\n')
            print(z['path'],len(z['fields']),[r['key']for r in z['fields']][:18],flush=True);time.sleep(1.8)
        a=[e for z in map(json.loads,f.read_text().splitlines())for e in z['fields']]
        if a and not p.exists():write(p,a)
if __name__=='__main__':run()
