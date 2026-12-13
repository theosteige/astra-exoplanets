"""Search approved TESS guest-investigator target lists for WT 813."""
from httpdata import *
import re,pandas as pd
from bs4 import BeautifulSoup
out=Path('results/tic197591675/sky')
u='https://heasarc.gsfc.nasa.gov/docs/tess/data/approved-programs/cycle8/'
def lookup():
    items=[]
    s=BeautifulSoup(ses().get(u,timeout=30).content,'html.parser')
    for a in s.select('a'):
        name=a.get('href','')
        if not re.fullmatch('G08[0-9]{3}.txt',name):continue
        path=out/(name+'.json')
        if path.exists():items.append(json.loads(path.read_text()));continue
        time.sleep(.62)
        try:
            r=ses().get(u+name,timeout=(15,80));r.raise_for_status()
            assert r.content.startswith(b'# TESS')
            matches=[row for row in r.text.splitlines() if re.search(r'(?<![0-9])19759167[35](?![0-9])',row)]
            title=re.search('Title: *(.*)',r.text).group(1)[:160]
            obj=dict(program=name[:-4],size=len(r.content),sha=sha(r.content),url=u+name,title=title,rows=matches)
            if matches:print(name,title,matches,flush=True);save(path.with_suffix('.txt'),r.text[:2350].encode())
            save(path,json.dumps(obj,indent=1).encode());items.append(obj)
        except Exception as e:print('failed',name,repr(e)[:140],flush=True)
    pd.DataFrame(items).to_csv(out/'guest_investigators.csv',index=False)
    print('checked',len(items))
if __name__=='__main__':lookup()
