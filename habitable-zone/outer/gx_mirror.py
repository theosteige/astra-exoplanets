"""Metadata-only VizieR catalogue search on its public CfA mirror after the two TAP timeouts."""
from gx_cds import *
from bs4 import BeautifulSoup
def collect():
    safe()
    for keyword in ['SPECULOOS','PINES','EDEN','TRAPPIST-South']:
        f=F/('mirror_'+keyword+'.json')
        if f.exists():continue
        u='https://vizier.cfa.harvard.edu/viz-bin/VizieR-2'
        m,b=get(u,{'-words':keyword,'-meta':'1'},30);data=[]
        if m.get('status')==200:
            dom=BeautifulSoup(b,'html.parser')
            vals=sorted(set(s.get('value','')for s in dom.select('input[name="-source"]')))
            vals=[s for s in vals if s.startswith(('I/','II/','III/','IV/','V/','VI/','J/'))]
            data+=vals
            for tag in dom.find_all('a',href=True):
                h=tag['href'];h=h.replace('%2F','/').replace('%2B','+')
                if any(s in h for s in ('-source=','/viz-bin/cat/','/viz-bin/ReadMe/')):
                    pat=re.search(r'(?:[?&]-source=|/viz-bin/(?:cat|ReadMe)/)(J/[a-zA-Z0-9+./_-]+)',h)
                    if pat:data.append(pat.group(1))
        m.update(catalogues=sorted(set(data)));jwrite(f,m)
        print(keyword,m.get('status',m.get('error')),len(b),len(m['catalogues']),m['catalogues'][:5],flush=True)
        if m.get('status')==429:break
        time.sleep(1.)
if __name__=='__main__':collect()
