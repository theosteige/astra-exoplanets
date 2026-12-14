"""Target-local context in the exact public claim documents already matched."""
from nv_base import *
def run():
    sources={}
    for tree in ['exo_tree.txt','sky_tree.txt']:
        path=Path('../refs')/tree;url=path.read_text().splitlines()[0]
        u,r=url.split('/')[4:6];sources[r]=f'https://raw.githubusercontent.com/{u}/{r}/'+url.split('/')[-1]+'/'
    docs={};out=[]
    for base in [D,D/'more']:
        objects=read(base/'objects.csv')
        for z in json.loads((base/'reports.json').read_bytes())['hits']:
            t=z['tic'];aliases=[r['name']for r in objects if r['tic']==t and r['name'].startswith('TOI-')]
            p=z['path'];project,path=p.split('/',1)
            if project not in sources:continue
            if p not in docs:
                d,b=get(sources[project]+path)
                if d.get('sha256')!=z['sha256']:raise ValueError('archive content '+p)
                docs[p]=b.decode(errors='ignore')
                time.sleep(.5)
            text=docs[p];pattern=r'(?<!\d)'+t+r'(?!\d)'
            for alias in aliases:pattern+='|'+alias.replace('TOI-',r'TOI[ _-]?')+r'(?!\d)'
            hits=list(re.finditer(pattern,text,re.I))
            sections=[' '.join(text[max(0,i.start()-160):i.end()+230].split())for i in hits[:3]]
            if not sections and p.endswith('.json'):
                j=json.loads(text)
                sections=[k+'='+str(v)[:100]for k,v in j.items()if re.search('period|signal|status|disposition|comment',k,re.I)]
            out.append(dict(path=p,tic=t,sha256=z['sha256'],n=len(hits),url=sources[project]+path,numbers=sorted(set(re.findall(r'[0-9]+\.\d{2,}',' '.join(sections)))),context_sha256=sha(json.dumps(sections).encode())))
            print(t,p,sections[:1],flush=True)
    jwrite(D/'contexts.json',out)
if __name__=='__main__':run()
