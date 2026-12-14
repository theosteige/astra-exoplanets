"""Supplementary SIMBAD LP or other alias searches. Retain every source response and digest."""
from records import *
import textcheck
import xml.etree.ElementTree as ET
from urllib.parse import quote

def query(idx,terms):
    row,tic=coords(idx);base=ROOT/str(tic)
    assert not Path(f'forecasts/{row["source_id"]}.json').exists()
    assert terms and len(set(terms))==len(terms)
    summary=dict(tic=tic,source_id=row['source_id'],terms=terms,started=utc())
    search=' OR '.join('"'+v+'"'for v in terms)
    prefix='more_'+hashlib.sha256(search.encode()).hexdigest()[:12]
    data=textcheck.run(terms)
    (base/(prefix+'_local.json')).write_text(json.dumps(data,indent=1)+'\n')
    summary['local']=data['hits']
    for k,url,params in [
      ('datacite','https://api.datacite.org/dois',{'query':'('+search+')','page[size]':30}),
      ('zenodo','https://zenodo.org/api/records',dict(q='('+search+')',size=25)),
      ('arxiv','https://export.arxiv.org/api/query',dict(search_query=' OR '.join('all:"'+v+'"'for v in terms),max_results=30))]:
        b=fetch(base,prefix+'_'+k+'.gz',url,params)
        if not b:summary[k]=None;continue
        if k=='arxiv':
            tree=ET.fromstring(b)
            summary[k]=dict(n=int(tree.find('{http://a9.com/-/spec/opensearch/1.1/}totalResults').text),titles=[n.text for n in tree.findall('{http://www.w3.org/2005/Atom}entry/{http://www.w3.org/2005/Atom}title')])
        elif k=='datacite':
            obj=json.loads(b)
            summary[k]=dict(n=obj['meta']['total'],titles=[(v['id'],v['attributes']['titles'])for v in obj['data']])
        else:
            obj=json.loads(b)
            summary[k]=dict(n=obj['hits']['total'],titles=[(v['id'],v['metadata']['title'])for v in obj['hits']['hits']])
        print(k,summary[k]['n'],str(summary[k]['titles'])[:250],flush=True)
    name=prefix+'_arxivsite.html.gz'
    b=fetch(base,name,'https://arxiv.org/search/',dict(query='"'+terms[0]+'"',searchtype='all',abstracts='show',order='-announced_date_first',size=50))
    if b:
        soup=BeautifulSoup(b,'html.parser');found=soup.select('li.arxiv-result')
        text=' '.join(soup.get_text(' ',strip=True).split()).lower()
        no=any(k in text for k in ['sorry, your query','no results','did not produce any results','did not return any results','sorry, your search','yielded no results'])
        summary['site']=dict(alias=terms[0],known_empty=no,rows=len(found)if(no or found)else None,titles=[' '.join(n.select_one('.title').stripped_strings) for n in found])
        print('site',summary['site'],flush=True)
    summary['finished']=utc()
    (base/(prefix+'_extra.json')).write_text(json.dumps(summary,indent=1)+'\n')
    (base/'extra_alias.py').write_bytes(Path(__file__).read_bytes())
    print('matches in prior corpora',len(summary['local']),flush=True)
if __name__=='__main__':query(int(sys.argv[1]),sys.argv[2:])
