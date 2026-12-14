"""Stream published static alias and bibliography searches without opening data."""
import sys, json,re
from pathlib import Path
from public_records import R, arxiv
def terms(tic):
    d=R/str(tic)
    if not (d/'exofop.json').exists():return []
    names=json.loads((d/'exofop.json').read_bytes())['basic_info']['star_names']
    x=[str(tic)]
    for a,b in re.findall(r'2MASS (J\d{8}[+-]\d{7})|Gaia DR[234] (\d+)',names):
        for ident in (a,b):
            if ident and ident not in x:x.append(ident)
    return x
def cross(tics):
    for tic in tics:
        x=terms(tic)
        if not x:
            print('no record',tic,flush=True)
            continue
        dest=R/str(tic)/'arxiv.json'
        if dest.exists():
            v=json.loads(dest.read_bytes())
            if set(i['term']for i in v)==set(x) and all(i.get('first_page_count')is not None for i in v):continue
        arxiv(tic,x)
if __name__=='__main__':cross(sys.argv[1:])
