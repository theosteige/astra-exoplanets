"""Public static 2022 Gemini speckle records only. No orbital tests."""
from revisit_data import *
import public_records as pub
from astropy.io import fits
from bs4 import BeautifulSoup as Soup
import hashlib,re
folder=HERE/'static'/'44568897'
def audit():
    tic=44568897;src=pub.R/str(tic)
    v=json.loads((src/'exofop.json').read_bytes())
    rows=v['files']
    assert len(rows)==7 and all(r['ftype']=='Image' and str(r['ftag'])=='417852' and '20220308' in r['fname'] and str(tic) in r['fname']for r in rows)
    out=[]
    base='https://exofop.ipac.caltech.edu/tess/'
    data=pub.fetch(src/'tag417852.html.gz',base+'view_tag.php?tag=417852')
    if data:
        soup=Soup(data,'html.parser')
        print('tag',len(data),str(tic)in soup.get_text(),flush=True)
    for r in rows:
        name=r['fname'];url=base+'get_file.php?id='+str(r['fid'])
        b=pub.fetch(src/name,url)
        if not b or b.lstrip().startswith(b'<'):
            print('unavailable',name,flush=True);continue
        entry=dict(filename=name,url=url,sha256=digest(b),bytes=len(b))
        if r['fext']=='dat':
            lines=b.decode(errors='replace').strip().splitlines()
            entry.update(lines=len(lines),first=lines[:6])
            if any(v.lower() in b.lower()for v in (b'error',b'permission',b'login')):raise ValueError('no access')
            save(folder/name,b)
        if r['fext']=='pdf':
            import pymupdf
            doc=pymupdf.open(stream=b,filetype='pdf')
            text='\n'.join(p.get_text()for p in doc)
            entry.update(npages=len(doc),characters=len(text),keywords=re.findall(r'\b(?:period|companion|days|transit|TOI|CTOI|binary|secondary|contrast)\b',text,re.I))
        if r['fext']=='fits':
            with fits.open(io.BytesIO(b))as f:
                hdr=f[0].header
                entry.update(shape=list(f[0].data.shape),object=str(hdr.get('OBJECT')),date=str(hdr.get('DATE-OBS')))
        print(name,entry['bytes'],entry.get('object',''),entry.get('first',[])[:2],entry.get('keywords',[])[:3],flush=True)
        out.append(entry)
    folder.mkdir(parents=True,exist_ok=True)
    save(folder/'products.json',(json.dumps(out,indent=1)+'\n').encode())
if __name__=='__main__':audit()

