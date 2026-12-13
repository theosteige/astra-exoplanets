"""Cross-check an archive export against Git's content-addressed tree.

Public byte searches include programs, notebooks, captions, and data tables.
File names are matched too. Graphics, binary formats and PDF pages can still
contain non-textual information. Review any hits with their original context.
"""
from pathlib import Path
import json,sys,hashlib,re,zipfile,datetime,stat,os,collections
TOP=Path(__file__).resolve().parents[1]
INDEX={
 'sky':('macrogrants/skydex','9a5a2cb710f86f96baee990c3b489d8405b23264','7ea2522a8b0ba0db638fba8dc67a3f7420b80eb7'),
 'exo':('colindm/exofinder','076f4e388afc5de00a04f6b646cc104c958dae32','5fecbceae6db714b5a540163222dcb50dca4e1fa')}
ZEN='06bf3a24e0370c0ce1e38a6f7212d6310caa0fb301feac7cbf384eed342a57ce'
def git_id(kind,b):return hashlib.sha1(kind+b' '+str(len(b)).encode()+b'\0'+b).digest()
def tree_id(tree):
    parts=[]
    for path,v in tree.items():
        if isinstance(v,dict):flag,digest=b'40000',tree_id(v)
        else:flag,digest=v
        n=path.encode()
        parts.append((n+(b'/' if flag==b'40000'else b''),flag+b' '+n+b'\0'+digest))
    return git_id(b'tree',b''.join(z[1]for z in sorted(parts)))
def match(z,fn,patterns,git):
    found=collections.defaultdict(list);total=0;count=0;dirs={};extensions=collections.Counter()
    for f in z.infolist():
        if f.is_dir():continue
        b=z.read(f);n=f.filename.split('/',1)[1] if git else f.filename
        mode=f.external_attr>>16
        if git:
            d=dirs;a=n.split('/')
            for x in a[:-1]:d=d.setdefault(x,{})
            assert a[-1]not in d
            d[a[-1]]=(b'120000'if stat.S_ISLNK(mode)else b'100755'if mode&0o111 else b'100644',git_id(b'blob',b))
        total+=len(b);count+=1
        extensions[Path(n).suffix.lower() or 'none']+=1
        for label,pattern in patterns.items():
            p=pattern.search(n.encode()) or pattern.search(b)
            if p:found[label].append([n,p.group(0).decode('utf8','replace')[:42],p.start()])
    return dict(file_count=count,bytes=total,tree=tree_id(dirs).hex()if git else None,
                extensions=dict(extensions.most_common(20)),hits=found)
def search(folder,terms,position=None,period=None):
    patterns={'id':re.compile(b'|'.join(re.escape(x.encode())for x in terms),re.I)}
    if position:
        x,y=position
        patterns['near_ra']=re.compile(rb'(?<![\d.])'+re.escape(f'{x:.4f}'[:-1].encode()))
        patterns['near_dec']=re.compile(re.escape(f'{y:.4f}'[:-1].encode()))
    if period:
        patterns['period']=re.compile(rb'(?<![\d.])'+re.escape(f'{period:.4f}'[:-1].encode()))
    out=TOP/'reports'/folder;out.mkdir(exist_ok=True,parents=True)
    results=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),terms=terms,
         filters={k:p.pattern.decode()for k,p in patterns.items()},catalogs={},
         limitations='Searches decoded archive member bytes and names. Numeric fragments are triage flags. No OCR, nested decompression, complete angular search or reading binary tables.')
    for key in ['H','exo','sky']:
        if key in INDEX:
            org,rev,digest=INDEX[key]
            url=f'https://codeload.github.com/{org}/zip/{rev}'
            fname=Path('refs/publication')/(key+'-'+rev+'.zip')
            if not fname.is_file() and key=='exo':fname=Path('ffi/repository/exo_records.zip')
        else:
            url='https://doi.org/10.5281/zenodo.24033274'
            fname=Path('outer/h_exoplanets_zenodo.zip')
        with fname.open('rb')as f:h=hashlib.file_digest(f,'sha256').hexdigest()
        with zipfile.ZipFile(fname)as z:record=match(z,fname,patterns,key in INDEX)
        record['url']=url;record['sha256']=h
        print(key,record['file_count'],record['tree'],{k:len(a)for k,a in record['hits'].items()},flush=True)
        if key in INDEX:
            record['expected_tree']=digest
            assert record['tree']==digest,key
        else:assert h==ZEN
        results['catalogs'][key]=record
    (out/'public_repositories.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='epic212609826':
        aliases=['212609826','178927572','3623596635563322112','13184159-1022026','131841.56-102202.6',
                 '13184159−1022026','131841.56−102202.6','13184159_1022026','13:18:41.56','13:18:41.60']
        search(sys.argv[1],aliases,(199.67313,-10.36740),17.95116)
    else:search(sys.argv[1],sys.argv[2:])
