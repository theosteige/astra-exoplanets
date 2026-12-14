"""Proof of public orbit claims. Only bibliography, aggregate planet hypotheses and official documentation."""
from nv_base import *
from bs4 import BeautifulSoup
V=Path('pairir/priority')
def run():
    src={'doi':'https://api.crossref.org/works/10.1051/0004-6361/202662807','esa':'https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_cu9pvp/sec_cu9pvp_dpacp226/','alpha':'https://www.aanda.org/articles/aa/abs/forth/aa62807-26/aa62807-26.html','hal':'https://api.archives-ouvertes.fr/search/?q=doiId_s%3A%2210.1051%2F0004-6361%2F202662807%22&fl=title_s,fileMain_s,uri_s,doiId_s&wt=json'}
    for name,url in src.items():
        f=V/(name+'.json')
        if f.exists():continue
        m,b=get(url,timeout=24)
        if m.get('status')==429:raise ValueError('cooldown')
        if m.get('status')==200:
            if name in ('esa','alpha'):
                doc=BeautifulSoup(b,'html.parser');links=[]
                for el in doc.find_all('a',href=True):
                    if re.search('pdf|dpacp226|[Pp]lanet|[Aa]strometric|[Oo]rbit|Gaia DR4 archive',el['href']+' '+el.get_text(' '))and len(el['href'])<200:links.append([el.get_text(' ',strip=True)[:96],el['href']])
                m.update(title=str(doc.title),links=links[:40])
            elif name=='doi':
                x=json.loads(b)['message'];m.update(data={k:x[k]for k in ('title','volume','page','published','link','resource')if k in x})
            else:m.update(articles=json.loads(b)['response']['docs'])
        jwrite(f,m);print(name,m.get('status',m.get('error')),m.get('title','')[:82],flush=True)
        time.sleep(1.5)
if __name__=='__main__':run()
