"""Independent discovery records, registered DOIs for data, notices and papers."""
from httpdata import *
import pandas as pd, numpy as np
from urllib.parse import quote,urlencode
PRO=Path('ref/prior_scan');PRO.mkdir(exist_ok=True)
HOSTS={63698669:['TOI-1892'],28116365:['TOI-4297'],80682484:['TOI-2810'],304142124:['TOI-1793','HD 95338'],356158613:['TOI-1449','KIC 4605317'],
     197591675:['WT 813','WT813','2MASS J21471621-4034046'],164767175:['HIP 8152','TOI-266'],279401333:['LP 773-43'],321805583:[]}
def data(t):
    tag=' OR '.join('"'+v+'"' for v in HOSTS[t]+[str(t)])
    u='https://api.datacite.org/dois?'+urlencode(dict(query=tag,**{'page[size]':100}),quote_via=quote)
    f=PRO/f'dc_{t}.json.gz'
    b=json.loads(document(u,f,lambda b:b[:1]==b'{'and b'"data"'in b[:120],gz=True))
    a=[v['attributes']for v in b['data']]
    print('DataCite',t,len(a),[(z['doi'],z['titles'][0]['title'][:90])for z in a[:7]],flush=True)
    return a
def lookup(t):
    tag=' OR '.join('"'+v+'"' for v in HOSTS[t]+[str(t)])
    u='https://api.openalex.org/works?'+urlencode({'filter':'title_and_abstract.search:'+tag,'per_page':40,
           'select':'id,doi,title,publication_date,primary_location','sort':'publication_date:desc'},quote_via=quote)
    f=PRO/f'alex_{t}.json.gz'
    b=json.loads(document(u,f,lambda b:b.startswith(b'{')and b'"results"'in b,gz=True))
    a=b['results']
    print('OpenAlex',t,len(a),[(z['doi'],str(z['title'])[:85])for z in a[:5]],flush=True)
def run(t):
    for fn in [data,lookup]:
        try:fn(t)
        except Exception as e:print('failed',t,fn.__name__,repr(e)[:130],flush=True)
if __name__=='__main__':parallel(run,HOSTS,2)

