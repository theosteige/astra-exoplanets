"""Check complementary catalogues and repository metadata for priority."""
from httpdata import *
from urllib.parse import urlencode,quote
import re,pandas as pd,numpy as np,io
F=Path('ref/other_catalogs');F.mkdir(exist_ok=True)
SC='https://sciscape.io/api/'
sid='17e2629023ac1bcbb507eb643afc93a73a34d8a9d1ba2357cc22bd7bc4f108cb'
def sci(t):
    if t=='source':
        url=SC+'publications/'+sid+'/sources'
    else:
        opts={'select':'id,title,abstract,accepted_at,keywords','limit':100}
        if t=='rvbank':opts['id']='eq.'+sid
        else:opts.update({'search_text':'plfts(simple).'+t,'order':'accepted_at.desc,id.desc'})
        url=SC+'catalog/publications?'+urlencode(opts,quote_via=quote)
    return json.loads(document(url,F/('scape_'+t.replace(' ','_')+'.json.gz'),lambda b:b[:1] in [b'[',b'{'],gz=True))
def scireport(t):
    w=sci(t)
    if isinstance(w,list):print(t,len(w),[x['title'][:115] for x in w[:4]],flush=True)
    else:print(t,str(w)[:500])
if __name__=='__main__':print(parallel(scireport,sys.argv[1:],2))

def scibundle():
    import zipfile
    descriptor=json.loads(document("https://longshelf.azaho.org/.well-known/sci/archive.json",F/'sci_descriptor.json',lambda s:s[0:1]==b'{'))
    url=descriptor['bundle_url'].format(id=sid)
    assert url.startswith('https://longshelf.azaho.org/bundles/')
    x=document(url,F/"rvbank_sci.zip",lambda b:b[:2]==b'PK' and len(b)<5.e7)
    return zipfile.ZipFile(io.BytesIO(x))


def eucatalog():
    arg=' or '.join('planet_status="'+k+'"' for k in ['confirmed','candidate','unconfirmed','controversial','retracted'])
    url='https://exoplanet.eu/catalog/csv/?query_f='+quote(arg)
    s=document(url,F/'eu_all.csv.gz',lambda b:len(b)>1.e5 and b'orbital_period'in b[:3500],gz=True)
    d=pd.read_csv(io.BytesIO(s),low_memory=False)
    return d.rename(columns={k:k.strip().lstrip('#').strip()for k in d})
def lit():
    z=scibundle()
    d=pd.DataFrame(json.loads(z.read('files/results/search/signals_lit.json')))
    d['tic']=pd.to_numeric(d.tic_id,errors='coerce').fillna(0.).astype('int64')
    return d

