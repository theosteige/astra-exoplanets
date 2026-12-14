"""Search indexed public Zenodo metadata and preserve checks on positive cases.

An index miss is not an exclusion of unindexed files or aliases. Call alongside
catalogue, publication, community and full repository searches.
"""
from public_records import *
from bs4 import BeautifulSoup
import zipfile
CACHE=Path('refs/zen')
TOP=Path(__file__).resolve().parents[1]
D=TOP/'provenance/zenodo'
def get(key,url):
    p=CACHE/(key+'.json')
    b=fetch(p,url)
    if not b:return None,dict(error='retrieval',url=url)
    h=json.loads(p.with_suffix('.json.meta').read_bytes())
    return json.loads(b),h
def audit(label,terms):
    q=' OR '.join('"'+s+'"'for s in terms if s)
    path=D/(label+'.json')
    if path.is_file():
        prior=json.loads(path.read_bytes())
        assert prior['query']==q
        if 'total' in prior:return prior['total']
    D.mkdir(exist_ok=True,parents=True)
    b,h=get(hashlib.sha256(q.encode()).hexdigest(),'https://zenodo.org/api/records?'+urlencode(dict(q=q,size=25)))
    r=dict(label=label,query=q,source=h)
    if b is not None:
        hit=b['hits']
        v=[dict(doi=x.get('doi'),record=x['id'],date=x['metadata'].get('publication_date'),title=x['metadata']['title'])for x in hit['hits']]
        r.update(total=hit['total'],first_page=v)
    path.write_text(json.dumps(r,indent=2,ensure_ascii=False)+'\n')
    print(label,r.get('total','error'),str(r.get('first_page',[]))[:320],flush=True)
    return r.get('total')
def reference():
    source,h=get('zen','https://zenodo.org/api/records/24897893')
    dc,g=get('dc','https://api.datacite.org/dois/10.5281/zenodo.24897893')
    obj=source['metadata']
    ref=dc['data']['attributes']
    assert ref['titles'][0]['title']==obj['title'] and obj['doi']==ref['doi']
    assert all(s in obj['title']for s in ['247458708','68573783','11.662'])
    sky=json.loads((TOP/'reports/epic247458708/public_repositories.json').read_bytes())['catalogs']['sky']
    group=[entry for entry in sky['hits']['id']if entry[1]=='247458708']
    assert len(group)==1
    out=dict(zenodo=h,datacite=g,skydex_index=group[0],doi=obj['doi'],published=obj['publication_date'],
             title=obj['title'],name=obj['creators'][0]['name'],found_period=11.66070592,reported_period=11.662,
             decision='prior public candidate, disqualified',
             withheld='Closed at the publication match. Public text encountered afterward precludes a blind test.')
    (TOP/'reports/epic247458708/prior.json').write_text(json.dumps(out,indent=2)+'\n')
def ksearch(folder):
    u=json.loads((TOP/'kepler'/folder/'identities.json').read_bytes())
    for r in u:
        if 'tic'not in r:continue
        t=r['nearest'];k=str(r['kic'])
        audit('kic'+k,['KIC '+k,'KIC'+k,'kplr'+k.zfill(9),'TIC '+str(r['tic']),t.get('GAIA',''),'J'+t['2MASS']if t.get('2MASS')else ''])
        time.sleep(1.6)
if __name__=='__main__':
    if sys.argv[1]=='verify':
        reference()
        m=audit('epic247458708',['247458708','68573783','3412353582553011712','04545700+2152176','045457.14+215217.7'])
        assert m and (D/'epic247458708.json').read_text().find('24897893')>=0
        audit('epic212609826',['212609826','178927572','3623596635563322112','13184159-1022026','131841.56-102202.6'])
    elif sys.argv[1]=='kepler':ksearch(sys.argv[2])
    else:audit(sys.argv[1],sys.argv[2:])
