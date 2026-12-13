"""Get public SPOC multi-sector DV evidence for independent pipeline comparison.
No shell code is read from archives or executed. Only MAST data products.
"""
from lightcurves import *
from concurrent.futures import ThreadPoolExecutor
import xml.etree.ElementTree as ET
from urllib.parse import quote
import re
import pymupdf
DV=Path('data/dv');DV.mkdir(exist_ok=True)
def index(t,s):
    base=links(t,s,'')[0];key=base.split('.com/')[1]
    u='https://stpubdata.s3.amazonaws.com/?list-type=2&prefix='+key
    z=document(u,DV/str(t)/f's{s:04d}.xml',lambda b:b'ListBucketResult'in b)
    files=[]
    for node in ET.fromstring(z).findall('.//{*}Key'):
        name=node.text.split('/')[-1]
        if not re.fullmatch('tess[0-9A-Za-z._-]+',name):continue
        if f'-{t:016}'not in name or '_dv'not in name:continue
        files.append(name)
    return files
def get(t,s,exts=('_dvr.xml','_dvs.pdf')):
    for name in index(t,s):
        if not name.endswith(exts):continue
        for url in links(t,s,name):
            try:
                p=DV/str(t)/name
                b=document(url,p,lambda a:a.startswith((b'%PDF',b'<?xml',b'SIMPLE')))
                if name.endswith('.pdf'):
                    with pymupdf.open(stream=b,filetype='pdf') as pdf:
                        p.with_suffix('.txt').write_text('\n\f\n'.join(v.get_text()for v in pdf))
                print(t,s,name,len(b),flush=True)
                break
            except Exception as e:print(t,str(e)[:140],flush=True)
if __name__=='__main__':
    work=[]
    for v in sys.argv[1:]:
        t,sec,*opts=v.split(':')
        work.append((int(t),int(sec),tuple(opts)if opts else ('_dvr.xml','_dvs.pdf')))
    with ThreadPoolExecutor(3)as pool:
        list(pool.map(lambda w:get(*w),work))

