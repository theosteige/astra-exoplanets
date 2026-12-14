"""Independent alias-query retry with API receipt and preserved initial failure."""
from records import *
from time import monotonic,sleep
def api(number):
    _,tic=coords(number)
    root=ROOT/str(tic)
    assert not Path('forecasts/'+str(read(root/'scan.json')['g'])+'.json').exists()
    orig=root/'scan.json';raw=read(orig)
    if 'n'in raw.get('arxiv',{}):print(number,'already covered');return
    failed=root/'scan_initial.json'
    if not failed.exists():failed.write_bytes(orig.read_bytes())
    query=' OR '.join('all:"'+s+'"' for s in raw['aliases'])
    k=fetch(root,'arxiv.gz','https://export.arxiv.org/api/query',
            dict(search_query=query,start=0,max_results=25))
    if k:
        val=int(re.search(rb'<opensearch:totalResults[^>]*>(\d+)<',k).group(1))
        print('RETRY',number,raw['aliases'],val,flush=True)
        inspect(number)
        assert read(orig)['arxiv']['n']==val
if __name__=='__main__':
    for i,x in enumerate(sys.argv[1:]):
        if i:sleep(4)
        api(int(x))
