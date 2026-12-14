"""Recompute the K2 Guest Observer white dwarf yield screen. No epoch data."""
import csv,io,json,hashlib,math,sys
from pathlib import Path
from nearby_catalog import pin
F=Path('findings/white_dwarfs')
def h(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def data(f):return list(csv.DictReader((F/f).open()))
def summary():
    if '--check' in sys.argv:
        for p,g in json.loads((F/'sha256.json').read_bytes()).items():assert h(p)==g,p
    for k,s in [('dr3_0','csv'),('dr3_15','csv'),('dr3_30','csv'),('atmos','tsv')]:
        assert h(F/(k+'.'+s))==json.loads((F/(k+'.json')).read_bytes())['sha256']
    meta=json.loads((F/'sources.json').read_bytes())
    ids=data('repeated.csv')
    assert len(ids)==579==meta['repeated']
    assert sum(int(x['count'])>0 for x in ids)==218
    g=data('dr3.csv')
    assert set(v['epic']for v in g)==set(v['epic']for v in ids if int(v['count'])>=2)
    assert len(g)==45 and max(float(v['pmatch'])for v in g)<3
    band=[v for v in g if float(v['Mg'])>10.]
    s={v['id']:v for v in band if .15<float(v['bprp'])<2.}
    assert len(band)==30 and len(s)==9
    lines=[a for a in (F/'atmos.tsv').read_text().splitlines()if a.strip()and not a.startswith('#')]
    header=lines[0].split('\t')
    m=[]
    for a in lines[1:]:
        if not a.startswith('WDJ'):continue
        d={n:v.strip()for n,v in zip(header,a.split('\t'))}
        v=s[d['GaiaEDR3']]
        m.append(dict(epic=v['epic'],**d))
    assert len(m)==len(s) and len(set(a['epic']for a in m))==len(s)
    high=[v for v in m if float(v['Pwd'])>.98]
    assert len(high)==7 and all(float(v['loggH'])>7.7 for v in high)
    out=io.StringIO()
    w=csv.DictWriter(out,fieldnames=m[0],lineterminator='\n')
    w.writeheader();w.writerows(sorted(m,key=lambda a:a['epic']))
    pin(F/'atmospheres.csv',out.getvalue().encode())
    print('Programs',len(meta['programs']),'repeat',len(ids),'two short',len(g),'colors',len(s),'high',len(high))
    if '--manifest'in sys.argv:
        p0=[str(p)for p in F.rglob('*')if p.is_file()and p.name!='sha256.json']
        p0.extend(['white_dwarf_feasibility.py','design/host_inventory/c19_supplement.csv.gz'])
        pin(F/'sha256.json',(json.dumps({p:h(p)for p in sorted(p0)},indent=2)+'\n').encode())
if __name__=='__main__':summary()
