"""Independent alias expansion, all DataCite prefixes and raw ExoFOP inspection."""
from records import *
import textcheck
def audit(idx):
    r,tic=coords(idx);base=ROOT/str(tic);s=read(base/'scan.json');terms=list(s['aliases'])
    if tic==71274837:terms+=['LP 1032-44','LP1032-44','LP 1032 44']
    x=read(base/'exofop.json');raw=gzip.decompress((base/'exofop.html.gz').read_bytes()).decode(errors='replace')
    if not('CTOI'in raw and str(tic)in raw and len(raw)>20000):
        raw=gzip.decompress((base/'retry.html.gz').read_bytes()).decode(errors='replace')
    assert int(x['basic_info']['tic_id'])==tic and 'CTOI'in raw and str(tic)in raw
    def tags(x):
        if isinstance(x,dict):
            for k,v in x.items():
                if 'tag'in k.lower()and v:yield k,v
                yield from tags(v)
        elif isinstance(x,list):
            for q in x:yield from tags(q)
    entries=list(tags(x))
    counts={k:len(x.get(k)or [])for k in ['planet_parameters','tois','ctois','time_series','files','imaging','spectroscopy','stellar_companions']}
    community=re.findall(r'Community Planet Candidates\s*<span[^>]*>([0-9]+)',raw)
    relevant=[' '.join(line.strip().split())[:350]for line in raw.splitlines()if re.search(r'\btag(s|name)?\b|\bcommunity\b|note\s?count|posttag|tagList',line,re.I)]
    out=dict(terms=terms,tic=tic,files=x.get('files'),fop_tags=entries,fop=counts,community=community,tag_context=relevant)
    query=' OR '.join(f'"{v}"'for v in terms)
    for label,url,params in [('datacite_all','https://api.datacite.org/dois',{'query':'('+query+')','page[size]':50}),('zenodo_more','https://zenodo.org/api/records',dict(q=query,size=25))]:
        b=fetch(base,label+'.gz',url,params)
        if not b:continue
        j=json.loads(b)
        if 'data'in j:out[label]=dict(n=j['meta']['total'],ids=[q.get('id')for q in j['data']])
        else:out[label]=dict(n=j['hits']['total'],ids=[q.get('id')for q in j['hits']['hits']])
    if len(terms)>len(s['aliases']):
        b=fetch(base,'arxiv_more.gz','https://export.arxiv.org/api/query',dict(search_query=' OR '.join('all:"'+v+'"'for v in terms),max_results=40))
        if b:
            import xml.etree.ElementTree as ET
            out['arxiv_extra']=int(ET.fromstring(b).find('{http://a9.com/-/spec/opensearch/1.1/}totalResults').text)
        local=textcheck.run(terms)
        (base/'local_extra.json').write_text(json.dumps(local,indent=1)+'\n')
        out['extra_hits']=local['hits']
    out.update(utc=utc())
    (base/'annex.json').write_text(json.dumps(out,indent=1)+'\n')
    print('ANNEX',idx,tic,entries,community,counts,out.get('datacite_all'),out.get('zenodo_more'),out.get('arxiv_extra'),len(out.get('extra_hits',[])),flush=True)
if __name__=='__main__':
    for i in sys.argv[1:]:audit(int(i))
