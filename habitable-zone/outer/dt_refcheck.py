"""Locate the Gaia paper by exact bibliographic identifiers. No epoch or archive links are followed."""
from dt_literature import *
def refs():
    for k,url,q in [('openalex','https://api.openalex.org/works/https://doi.org/10.1051/0004-6361/202662807',{'select':'id,doi,display_name,open_access,locations'}),('haltitle','https://api.archives-ouvertes.fr/search/',{'q':'title_t:"High-accuracy dynamics of the nearest stars"','fl':'title_s,uri_s,fileMain_s,doiId_s','wt':'json'}),('s2','https://api.semanticscholar.org/graph/v1/paper/DOI:10.1051/0004-6361/202662807',{'fields':'title,openAccessPdf'})]:
        f=V/(k+'.json')
        if f.exists():continue
        m,b=get(url,q,20)
        if m.get('status')==200:
            x=json.loads(b)
            if k=='openalex':m.update(title=x['display_name'],links=[{'land':r.get('landing_page_url'),'pdf':r.get('pdf_url')}for r in x['locations']])
            if k=='haltitle':m.update(articles=x['response']['docs'])
            if k=='s2':m.update(title=x['title'],links=x['openAccessPdf'])
        jwrite(f,m);print(k,m.get('status'),str(m.get('links',m.get('articles')))[:270],flush=True)
        time.sleep(1.5)
if __name__=='__main__':refs()
