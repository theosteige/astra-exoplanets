"""Supplementary catalogue of faint TESS candidates in ULTRASAT fields."""
from public_records import *
from concurrent.futures import ThreadPoolExecutor
root=Path('refs/lastovka')
def manifest():
    b=fetch(root/'zenodo.json','https://zenodo.org/api/records/23504163')
    if b:
        z=json.loads(b)
        print(z['metadata']['title'],[(f['key'],f['size'])for f in z['files']][:18],flush=True)
        for f in z['files']:
            if f['size']>6000000:continue
            key=Path(f['key']).name
            b=fetch(root/key,f['links']['self'])
            if not b:continue
            assert 'md5:'+hashlib.md5(b).hexdigest()==f['checksum']
            if b'198079261'in b:
                print('match',key,[x[:210]for x in b.splitlines()if b'198079261'in x][:3],flush=True)
def paper():
    b=fetch(root/'lastovka.pdf','https://arxiv.org/pdf/2610.28518')
    if b:
        import pymupdf
        with pymupdf.open(stream=b,filetype='pdf')as doc:
            for i,p in enumerate(doc):
                s=p.get_text()
                if '198079261'in s:
                    j=s.index('198079261'); print(i+1,s[j-95:j+200],flush=True)
            (root/'lastovka.txt').write_text(''.join(p.get_text()for p in doc))
if __name__=='__main__':
    with ThreadPoolExecutor(2) as ex:list(ex.map(lambda f:f(),[manifest,paper]))
