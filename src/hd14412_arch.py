from httpdata import *
from urllib.parse import urlencode
import io,pandas as pd
D=Path('data/focused/72748794');D.mkdir(parents=True,exist_ok=True)
mirrors=['vizier.cfa.harvard.edu','vizier.nao.ac.jp','vizier.inasan.ru','vizier.iucaa.in','vizier.unistra.fr','vizier.china-vo.org']
def get1(u):
    try:
        a=requests.get(u,timeout=(8,24))
        print(u[:57],a.status_code,len(a.content),flush=True)
        if a.ok and (b'#Column'in a.content or b'Byte-by-byte' in a.content):
            print(a.content[:70],a.content[-186:],flush=True)
            return u,a.content
    except Exception as e:print(str(e)[:96],flush=True)
def acquire():
    urls=['https://'+s+'/viz-bin/asu-tsv?'+urlencode({'-source':'J/AJ/170/343/table5','HD':'14412','-out.max':5000})+'&-out.all'for s in mirrors]
    urls+=['https://iopscience.iop.org/1538-3881/170/6/343/suppdata/ajae0b62t5_mrt.txt','https://content.cld.iop.org/journals/1538-3881/170/6/343/revision1/ajae0b62t5_mrt.txt','https://iopscience.iop.org/article/10.3847/1538-3881/ae0b62/suppdata/ajae0b62t5_mrt.txt']
    with ThreadPoolExecutor(3)as pool:
        for val in pool.map(get1,urls):
            if val is None: continue
            url,b=val
            f=D/('harada_2025.tsv.gz' if b'#Column'in b else 'harada_2025.mrt.gz')
            if f.exists(): continue
            save(f,gzip.compress(b))
            save(f.with_name(f.name+'.json'),json.dumps(dict(url=url,sha256=sha(b),timestamp=time.time()),indent=1).encode())
if __name__=='__main__':acquire()
