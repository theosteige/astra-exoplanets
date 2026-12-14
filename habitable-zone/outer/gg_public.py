"""Static public catalog and alias screens. Never follow a target attachment."""
from nv_base import *
from pathlib import Path
import sys,tarfile,zipfile
U=Path('harpn649');T='236743275';GP=Path('gaps')
def fop():
    q=U/'exofop.json';d=U/'raw_metadata.json'
    if d.exists():return
    h,b=get('https://exofop.ipac.caltech.edu/tess/target.php',dict(id=T,json=''),35)
    if h.get('status')!=200 or not b.lstrip().startswith(b'{'):raise ValueError('public metadata unavailable')
    v=json.loads(b)
    labels=v.get('basic_info',{}).get('star_names','')
    if T not in labels:raise ValueError('ID')
    q.write_bytes(b)
    flags=[]
    def walk(name,x):
        if isinstance(x,list):
            for t in x:walk(name,t)
        elif isinstance(x,dict):
            for k,a in x.items():walk(name+'/'+k,a)
        elif x is not None and str(x)and re.search(r'tag|note|comment|desc|period|/per$|verdict|variable|planet|/toi$|/fname$',name,re.I):
            flags.append(dict(path=name,value=str(x)))
    walk('',v)
    jwrite(d,dict(h,labels=labels,lists={k:len(y)for k,y in v.items()if isinstance(y,list)},flags=flags))
    print(labels,[(k,len(y))for k,y in v.items()if isinstance(y,list)and len(y)],len(flags))
def reports():
    d=json.loads((U/'raw_metadata.json').read_bytes())
    name,=read(U/'stars.csv')
    lookup={name['tic'],name['source_id'],name['tm'],*name['aliases'].split('|')}
    lookup.update(z.strip()for z in d['labels'].split(',')if len(z.strip())>=6)
    def fmt(v):return r'[\s+_.-]*'.join(re.escape(q)for q in re.split(r'[^A-Za-z0-9]+',v.strip())if q)
    expr=re.compile(r'(?<![a-z0-9])(?:'+'|'.join(fmt(x)for x in sorted(lookup))+r')(?![a-z0-9])',re.I)
    refs=json.loads(Path('uves/public/reports.json').read_bytes())['meta']
    matches=[];seen={}
    def check(filename,b):
        v=sorted(set(expr.findall(filename+'\n'+b.decode(errors='ignore'))))
        if v:matches.append(dict(source=filename,sha256=sha(b),names=v))
    for key in ('nasa_ps.dat','nasa_toi.dat','exo_toi.dat','exo_ctoi.dat'):
        path=H/'ref'/key;check(key,path.read_bytes());seen[key]=dict(sha256=dig(path))
    f=Path('h_exoplanets_zenodo.zip')
    if dig(f)!=refs['H Company']['archive_sha256']:raise ValueError('Zenodo')
    with zipfile.ZipFile(f)as z:
        v=[x for x in z.namelist()if x.endswith(('.txt','.md','.csv','.json','.py'))]
        for name0 in v:check('zenodo/'+name0,z.read(name0))
    seen['zenodo']=dict(sha256=dig(f),n=len(v))
    for tag in ('exofinder','skydex'):
        r=refs[tag];p=Path('../refs')/('exo_tree.txt'if tag=='exofinder'else'sky_tree.txt')
        if dig(p)!=r['tree_sha256']:raise ValueError('tree')
        expected={s for s in p.read_text().splitlines()[1:]if s.endswith(('.json','.md'))}
        if len(expected)!=r['files']:raise ValueError('roster')
        tree=hashlib.sha256()
        with requests.get(r['archive'],stream=True,timeout=(12,95))as response:
            response.raise_for_status()
            with tarfile.open(fileobj=response.raw,mode='r|gz')as archive:
                for unit in archive:
                    k=unit.name.partition('/')[2]
                    if not unit.isfile()or k not in expected:continue
                    if unit.size>16000000:raise ValueError('file cap')
                    data=archive.extractfile(unit).read();check(tag+'/'+k,data);tree.update((k+' '+sha(data)+'\n').encode());expected.remove(k)
        if expected:raise ValueError('archive coverage')
        seen[tag]=dict(r,digest=tree.hexdigest())
        print(tag,r['files'],len(matches),flush=True)
    path=U/'corpus.json'
    if path.exists():raise ValueError('existing')
    jwrite(path,dict(utc=now(),ids=sorted(lookup),checks=seen,matches=matches,scope='Pinned public static copy, exact-alias pass. Source changes and attachments have not been checked.'))
    print(len(matches),matches[:4])
if __name__=='__main__':
    if (U/'time_lock.json').exists():raise ValueError('sealed')
    if sys.argv[1]=='fop':fop()
    elif sys.argv[1]=='reports':reports()
    else:raise ValueError('scope')
