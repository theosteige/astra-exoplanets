"""Search DOI-indexed metadata and retain queries, titles and response hashes."""
from zenodo_match import audit,TOP,get,hashlib,urlencode,time,json,Path,sys
DEST=TOP/'provenance/datacite'
def find(label,terms):
    DEST.mkdir(exist_ok=True,parents=True)
    q=' OR '.join('"'+s+'"'for s in terms if s)
    path=DEST/(label+'.json')
    if path.exists():
        data=json.loads(path.read_bytes())
        assert data['query']==q
        if 'total'in data:return data
    url='https://api.datacite.org/dois?'+urlencode({'query':q,'page[size]':50})
    b,h=get('dc_'+hashlib.sha256(url.encode()).hexdigest(),url)
    r=dict(label=label,query=q,source=h)
    if b is not None:
        r.update(total=b['meta']['total'],first_page=[
            dict(doi=x['id'],title=x['attributes']['titles'][0]['title'],
                 date=x['attributes'].get('published'))for x in b['data']])
    path.write_text(json.dumps(r,indent=2,ensure_ascii=False)+'\n')
    print(label,r.get('total','error'),str(r.get('first_page',[]))[:320],flush=True)
    return r
def series(records,zen=False):
    for lab,terms in records:
        if zen:audit(lab,terms)
        find(lab,terms);time.sleep(1.2)
def kepler(n):
    u=json.loads((TOP/'kepler'/n/'identities.json').read_bytes())
    for r in u:
        if 'tic'not in r:continue
        t=r['nearest'];k=str(r['kic'])
        yield 'kic'+k,['KIC '+k,'KIC'+k,'kplr'+k.zfill(9),'TIC '+str(r['tic']),t.get('GAIA',''),'J'+t['2MASS']if t.get('2MASS')else '']
if __name__=='__main__':
    if sys.argv[1]=='kepler':series(kepler(sys.argv[2]))
    elif sys.argv[1]=='epics':series([('epic'+k,[k]+v)for k,v in json.loads(Path(sys.argv[2]).read_bytes()).items()],True)
    else:find(sys.argv[1],sys.argv[2:])
