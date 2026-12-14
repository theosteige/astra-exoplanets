"""Inspect only the public column dictionary for quality flags and units."""
from hx_nights import *
from bs4 import BeautifulSoup
def fetch():
    p=HXR/'readme.json'
    if p.exists()or(HXR/'allocation.json').exists():raise FileExistsError
    url='https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/A%2BA/702/A68?format=html&tex=true'
    info,b=get(url,timeout=45)
    if info.get('status')!=200:raise RuntimeError(info.get('status'))
    s=BeautifulSoup(b,'html.parser').get_text(' ',strip=False)
    if 'RVflag'not in s or 'tablea1'not in s.lower():raise ValueError('dictionary unavailable')
    lines=[t.strip()for t in s.splitlines()if t.strip()]
    start=next(i for i,z in enumerate(lines)if re.search(r'Note \(5\)',z))
    clues=[z for z in lines if 'RVcor'in z or 'RVflag'in z]+lines[start:start+15]
    jwrite(p,dict(info,lines=clues));print('\n'.join(clues)[:800])
if __name__=='__main__':fetch()
