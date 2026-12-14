"""Review candidate public-record matches with the source row and column, no new observations."""
from design import *
import zipfile,os,re
def review():
 base=Path(os.environ['OLD'])/'ref';ref=D.parent.parent/'refs';matches=read(D/'local.json')
 out={}
 for k,a in matches['hits'].items():
  for file,key,term in a:
   path=base/file if file.endswith('.dat')else ref/file if file.endswith('.txt')else D.parent.parent/'ffi/repository'/file if file in ('exo_records.zip','sky_records.zip')else ref/'publication'/file
   assert path.is_file()and digest(path)==matches['sources'][file]['sha256']
   if not file.endswith('.zip'):blob=path.read_bytes()
   else:
    with zipfile.ZipFile(path)as z:blob=z.read(key)
   rows0=blob.decode('utf-8',errors='replace').splitlines()
   for i,s in enumerate(rows0):
    hit=re.search(r'(?<![0-9])'+re.escape(term)+r'(?![0-9])',s,re.I)
    if not hit:continue
    n,m=hit.span();excerpt=s[max(0,n-85):m+85]
    out.setdefault(k,[]).append(dict(match=term,key=key,record=i+1,row_sha=sha(s.encode()),excerpt=excerpt))
    print(k,i+1,excerpt[:180])
 (D/'prior_rows.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':review()
