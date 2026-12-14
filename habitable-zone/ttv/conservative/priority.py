"""A literal identity screen in the public H Company, Skydex and Exofinder catalogs."""
from identity import *
rows=read
import zipfile,stat,collections,re,datetime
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
def audit():
 targets={};totals={}
 for q in rows(D/'eligible.csv'):
  if q['ranked']!='1':continue
  for code in ['KIC','TIC','GaiaDR3','tm']:
   val=q[code].split('J')[-1].encode();assert len(val)>5 and val not in targets
   targets[val]=[q['KIC'],code]
 assert len(targets)==4*len(json.loads((D/'local.json').read_text())['terms'])
 pattern=re.compile(rb'[0-9]{6,}(?:[+-][0-9]{7})?')
 def check(b,name,kind):
  for m in pattern.finditer(b):
   val=m[0]
   if val not in targets:continue
   start,end=m.span()
   if start and b[start-1:start]in b'0123456789':continue
   if end<len(b)and b[end:end+1]in b'0123456789':continue
   host,code=targets[val]
   fragment=b[max(start-72,0):end+72].decode('utf-8','replace').replace('\n',' ')
   hits.append(dict(KIC=host,field=code,kind=kind,identifier=val.decode(),path=name,index=start,fragment=fragment))
 for c in ('H','sky','exo'):
  if c=='H':path=D.parent.parent/'outer/h_exoplanets_zenodo.zip';url='https://doi.org/10.5281/zenodo.24033274'
  else:
   org,rev,tag=INDEX[c];url=f'https://codeload.github.com/{org}/zip/{rev}'
   path=D.parent.parent/('refs/publication/sky-'+rev+'.zip'if c=='sky'else'ffi/repository/exo_records.zip')
  with path.open('rb')as f:hh=hashlib.file_digest(f,'sha256').hexdigest()
  n=0;t=0;hits=[];tree={}
  with zipfile.ZipFile(path)as z:
   for f in z.infolist():
    if f.is_dir():continue
    name=f.filename.split('/',1)[-1]if c!='H'else f.filename
    b=z.read(f);n+=1;t+=len(b)
    check(name.encode(),name,'name');check(b,name,'bytes')
    if c!='H':
     parts=name.split('/');d=tree
     for j in parts[:-1]:d=d.setdefault(j,{})
     mode=f.external_attr>>16
     assert parts[-1]not in d
     d[parts[-1]]=(b'120000'if stat.S_ISLNK(mode)else b'100755'if mode&0o111 else b'100644',git_id(b'blob',b))
  key=None if c=='H'else tree_id(tree).hex()
  if c=='H':assert hh==ZEN
  else:assert key==tag,(c,key,tag)
  print(c,n,t,len(hits),collections.Counter(v['field']for v in hits),flush=True)
  totals[c]=dict(url=url,git_tree=key,sha256=hh,members=n,bytes=t,hits=hits)
 (D/'priority.json').write_text(json.dumps(dict(checked=datetime.datetime.now(datetime.timezone.utc).isoformat(),queries={k.decode():v for k,v in targets.items()},sources=totals,limitations='Literal numeric KIC, TIC, Gaia DR3 and 2MASS coordinate names in decompressed bytes and file names. Numeric substrings in decimals possible. No OCR, recursive decoding or blind coordinate search.'),indent=1)+'\n')
if __name__=='__main__':audit()
