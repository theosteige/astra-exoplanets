"""Verify the advanced-search form echoed the literal alias group and its operators."""
from pathlib import Path
import json,gzip,hashlib
from bs4 import BeautifulSoup
from urllib.parse import urlsplit,parse_qs

def check(p):
    data=gzip.decompress(p.read_bytes())
    receipt=json.loads(p.with_suffix('.gz.meta').read_text())
    assert receipt['status']==200 and hashlib.sha256(data).hexdigest()==receipt['sha256']
    addr=urlsplit(receipt['url'])
    assert addr.hostname=='arxiv.org' and addr.path=='/search/advanced'
    q=parse_qs(addr.query)
    assert q['date-filter_by']==['all_dates']
    msg=BeautifulSoup(data,'html.parser')
    return q,msg,' '.join(msg.get_text(' ',strip=True).split())
def proof(base,names):
    path=base/'arxiv_advanced.html.gz'
    q,page,text=check(path)
    parts=[]
    for i,t in enumerate(names):
        key=f'terms-{i}-'
        verb='OR'if i else 'AND'
        assert q[key+'term']==['"'+t+'"'] and q[key+'operator']==[verb] and q[key+'field']==['all']
        parts.append(f'{verb} all="{t}"')
    assert '; '.join(parts)in text
    titles=[' '.join(v.select_one('.title').stripped_strings)for v in page.select('li.arxiv-result')]
    if not titles:
        assert 'Sorry, your query returned no results'in [t.get_text(' ',strip=True)for t in page.select('h1,h2')]
        return dict(n=0,method='arxiv.org/search/advanced all fields OR query with all quoted aliases')
    return dict(n=len(titles),method='official arXiv results on the first page only',titles=titles)
def audit():
    q,page,text=check(Path('controls/arxiv_positive.html.gz'))
    assert q['terms-1-term']==['"TOI-715"'] and q['terms-1-operator']==['OR']
    found=[v.get_text(' ',strip=True)for v in page.select('li.arxiv-result')]
    assert any('TOI-715' in ''.join(z.split()) and 'arXiv:2305.06206' in z for z in found)
    print('Advanced-search positive control, hits',len(found))
    for p in sorted(Path('priority').glob('*/arxiv_advanced.html.gz')):
        b=p.parent;s=json.loads((b/'scan.json').read_text());assert not Path('forecasts/'+str(s['g'])+'.json').exists()
        print('Advanced-search check',s['tic'],len(s['aliases']),'aliases',proof(b,s['aliases'])['n'],'hits')
if __name__=='__main__':audit()
