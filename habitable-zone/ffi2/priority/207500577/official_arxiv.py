"""When the API rate-limits a search, test every official arXiv all-field alias separately.
Preserve the original API failure and only mark a zero after checking each explicit message.
"""
from records import *
import shutil
def run(index):
    _,tic=coords(index);base=ROOT/str(tic)
    dst=base/'scan.json';orig=read(dst)
    assert not Path('forecasts/'+str(orig['g'])+'.json').exists()
    assert 'n'not in orig.get('arxiv',{}) and 'arxiv.gz HTTPError(' in (base/'errors.log').read_text()
    b=base/'scan_initial.json'
    if not b.exists():b.write_bytes(dst.read_bytes())
    assert read(b)['aliases']==orig['aliases']
    shutil.copyfile('official_arxiv.py',base/'official_arxiv.py')
    out=[];wait=False
    for name in orig['aliases']:
        slug='arxiv_'+re.sub('[^A-Za-z0-9-]+','_',name)+'.html.gz'
        if not (base/slug).exists():
            if wait:time.sleep(4.1)
            wait=True
        payload=fetch(base,slug,'https://arxiv.org/search/',dict(query='"'+name+'"',searchtype='all',abstracts='show',order='-announced_date_first',size=50))
        if not payload:
            out.append(dict(alias=name,known_empty=False,rows=None));continue
        soup=BeautifulSoup(payload,'html.parser')
        items=soup.select('li.arxiv-result')
        text=' '.join(soup.get_text(' ',strip=True).split())
        expected='Sorry, your query for all: "'+name+'" produced no results.'
        proof=expected if expected in text else None
        ok=bool(proof) and not items
        rec=read(base/(slug+'.meta'));assert rec['sha256']==hashlib.sha256(payload).hexdigest()
        out.append(dict(alias=name,known_empty=ok,rows=len(items)if ok or items else None,proof=proof,receipt=rec))
        print('ARXIV DIRECT',tic,name,ok,len(items),flush=True)
    (base/'arxiv_all_website.json').write_text(json.dumps(out,indent=1)+'\n')
    assert len(out)==len(orig['aliases']) and all(v['known_empty'] and v['rows']==0 for v in out)
    orig['arxiv']=dict(n=sum(v['rows']for v in out),method='arxiv.org/search all fields, quoted separately for every alias',api_status='unavailable, see errors.log and scan_initial.json',evidence='arxiv_all_website.json',completed=utc())
    dst.write_text(json.dumps(orig,indent=1)+'\n')
if __name__=='__main__':
    for i in sys.argv[1:]:run(int(i))
