"""Static descriptions, filename, byte units and row count only. Never request a table of observations."""
from xr_static import *
from bs4 import BeautifulSoup
from dt_tables import fields
import sys
TAB=['J/A+A/639/A50/table1','J/A+A/678/A90/hd99492']
def run():
    available();f=XR/'readme.jsonl'
    if f.exists():raise ValueError('frozen')
    for cat in TAB:
        name,table=cat.rsplit('/',1)
        urls=['https://cdsarc.cds.unistra.fr/ftp/cats/'+name+'/ReadMe','https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/'+name.replace('+','%2B')+'?format=html&tex=true']
        for url in urls:
            available();meta,b=get(url,timeout=35)
            if meta.get('status')in (403,429):raise RuntimeError('cooldown')
            out=dict(meta,path=cat,file=[],schema=[])
            if meta.get('status')==200 and b'File Summary'in b:
                content=BeautifulSoup(b,'html.parser').get_text()if b'<html' in b.lower()else b.decode('latin-1')
                in_table=False
                for line in content.splitlines():
                    if re.match('^\\s*'+table+'\\.dat\\s+[0-9]+',line,re.I):out['file'].append(line.strip())
                    if line.startswith('Byte-by-byte Description of file:'):
                        in_table=table.lower()+'.dat'in line.lower()or'name.dat'in line.lower()or '*.dat'in line.lower()
                    if line.startswith(('References:','Note (','Notes:')):in_table=False
                    if in_table and re.match(r'^\s*\d+\s*(?:-\s*\d+)?\s+[AIFED]\d+',line):out['schema'].append(line.strip()[:150])
            with f.open('a')as g:g.write(json.dumps(out,sort_keys=True)+'\n')
            print(cat,meta.get('status'),meta.get('nbytes'),out['file'],len(out['schema']),flush=True)
            time.sleep(2.2)
            if out['file']and out['schema']:break
def schema():
    available();p=XR/'fields.jsonl'
    if p.exists():raise ValueError('done')
    for path in TAB:
        v=fields(path);print(path,v.get('status'),[q['key']for q in v['fields']],flush=True)
        with p.open('a')as f:f.write(json.dumps(v,sort_keys=True)+'\n')
        time.sleep(3.4)
if __name__=='__main__':
    if sys.argv[1]=='readme':run()
    elif sys.argv[1]=='schema':schema()
    else:raise ValueError('stage')
