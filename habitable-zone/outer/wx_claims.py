"""Static public claims only, including alternate IDs in the explicitly named public corpora."""
from wx_meta import *
from uv_time import chosen,raw,UV
import tarfile,zipfile,sys,urllib.parse
def getid():return next(x for x in chosen()if x['id']=='u03')
def fop():
    a=getid();f=W/'fop.json'
    if f.exists():return
    u='https://exofop.ipac.caltech.edu/tess/target.php';d,b=get(u,{'id':a['tic'],'json':''})
    if d.get('status')!=200 or not b.startswith(b'{'):raise ValueError('ExoFOP response')
    j=json.loads(b)
    if 'basic_info'not in j or not a['tic']in j['basic_info']['star_names']:raise ValueError('identity')
    tags=[]
    def walk(k,v):
        if isinstance(v,dict):
            for field,val in v.items():walk(k+'/'+field,val)
        elif isinstance(v,list):
            for val in v:walk(k,val)
        elif v is not None and str(v)and re.search('tag|notes?|comment|desc|period|/per$|verdict|variable|planet|/toi$',k,re.I):
            tags.append(dict(path=k,entry=str(v)))
    walk('',j)
    v=dict(d,sections={q:len(t)for q,t in j.items()if isinstance(t,list)},flags=tags,
       hash_match=d['sha256']==raw(UV/'public/claims.json')[a['tic']]['raw_sha256'])
    jwrite(f,v)
    print('FOP',v['sections'],len(tags),v['hash_match'])
def corpus():
    a=getid();d=raw(UV/'public/reports.json')
    if (W/'prior.json').exists():raise FileExistsError
    ids=set([a['tic'],a['source_id'],a['tm'],a['label'],a['target_name'],'Wolf 918','GJ821','GL821','HIP 104432','LHS 65','PM J21092-1318','HIC 104432','2MASS J'+a['tm'],'NLTT 50633','LTT 8393','UCAC4 384-153409'])
    ids.update(k for k in a['aliases'].split('|')if len(k)>=7 and not k.startswith('[RHG'))
    def fmt(v):return r'[\s+_.-]*'.join(re.escape(q)for q in re.split(r'[^A-Za-z0-9]+',v.strip())if q)
    rex=re.compile(r'(?<![a-z0-9])(?:'+'|'.join(fmt(x)for x in sorted(ids))+r')(?![a-z0-9])',re.I)
    out=[];receipt={}
    def test(path,b):
        txt=path+'\n'+b.decode(errors='ignore');m=sorted(set(rex.findall(txt)))
        if m:out.append(dict(name=path,hit=m,sha=sha(b)))
    f=Path('h_exoplanets_zenodo.zip')
    if dig(f)!=d['meta']['H Company']['archive_sha256']:raise ValueError('archive')
    with zipfile.ZipFile(f)as src:
        ls=[k for k in src.namelist()if k.endswith(('.md','.json','.txt','.csv','.py'))]
        for k in ls:test('zenodo/'+k,src.read(k))
    receipt['zenodo']=dict(n=len(ls),sha256=dig(f))
    for tag in ['exofinder','skydex']:
        meta=d['meta'][tag];path=Path('../refs')/('exo_tree.txt'if tag=='exofinder'else 'sky_tree.txt')
        if dig(path)!=meta['tree_sha256']:raise ValueError('index')
        names={s for s in path.read_text().splitlines()[1:]if s.endswith(('.md','.json'))};n=len(names)
        if n!=meta['files']:raise ValueError('count')
        h=hashlib.sha256()
        with requests.get(meta['archive'],stream=True,timeout=(12,80))as resp:
            resp.raise_for_status()
            with tarfile.open(fileobj=resp.raw,mode='r|gz')as rf:
                for ent in rf:
                    key=ent.name.partition('/')[2]
                    if not ent.isfile()or key not in names:continue
                    if ent.size>16000000:raise ValueError('file cap')
                    b=rf.extractfile(ent).read();test(tag+'/'+key,b)
                    h.update((key+' '+sha(b)+'\n').encode());names.remove(key)
        if names:raise ValueError('tree drift')
        receipt[tag]=dict(n=n,sha256=h.hexdigest(),archive=meta['archive'])
        print(tag,n,len(out),flush=True)
    jwrite(W/'prior.json',dict(utc=now(),aliases=sorted(ids),findings=out,receipts=receipt))
if __name__=='__main__':fop();corpus()
