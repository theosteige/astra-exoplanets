"""Public directory-level metadata for SPORES-HWO II only. Never open an RV table."""
from nv_base import *
HW=Path('sporeshwo')
def listing():
    if (HW/'meta.json').exists()or(HW/'time_lock.json').exists():raise ValueError('prior')
    urls=['https://zenodo.org/api/records/17058228','https://cdsarc.cds.unistra.fr/ftp/J/AJ/170/343/ReadMe']
    logs=[]
    for j,url in enumerate(urls):
        info,b=get(url,timeout=45);logs.append(info)
        print(j,info.get('status',info.get('error')),len(b),flush=True)
        if info.get('status')==429:break
        if info.get('status')!=200:continue
        if j==0:
            d=json.loads(b)
            files=[dict(key=f['key'],size=f['size'],checksum=f['checksum'])for f in d['files']]
            print(d['doi'],str(d['metadata']['title'])[:130],len(files))
            if d['doi']!='10.5281/zenodo.17058229' or '10.3847/1538-3881/ae0b62'not in d['metadata']['title']:raise ValueError('identity')
            # Keep only top-level archive names and hashes. No per-exposure filename disclosures.
            jwrite(HW/'zenodo.json',dict(doi=d['doi'],title=d['metadata']['title'],files=files))
        if j==1 and 'File Summary' in b.decode('ascii','ignore')and b'J/AJ/170/343'in b:
            (HW/'ReadMe.txt').write_bytes(b)
        time.sleep(.7)
    jwrite(HW/'meta.json',logs)
if __name__=='__main__':listing()
