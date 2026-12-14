"""CDS metadata-only ReadMe availability for the two named journal articles."""
from nv_base import *
M=Path('maunder')
def query():
    p=M/'cds_meta.json'
    if p.exists()or(M/'time_lock.json').exists():raise ValueError('sealed')
    prior=json.loads((M/'schema_retry.json').read_bytes())
    if prior.get('status')==429:raise ValueError('429')
    logs=[]
    for s in ['543/1974','525/1687']:
        url='https://cdsarc.cds.unistra.fr/ftp/J/MNRAS/'+s+'/ReadMe'
        info,b=get(url,timeout=22);logs.append(info)
        print(s,info.get('status',info.get('error')),len(b))
        if info.get('status')==429:break
        if info.get('status')==200 and b'File Summary' in b and b'J/MNRAS/'+s.encode()in b:
            # Retain article and file descriptions only.
            header=b.split(b'Byte-by-byte')[0]
            (M/('readme_'+s.split('/')[0]+'.txt')).write_bytes(header)
        time.sleep(.6)
    jwrite(p,logs)
if __name__=='__main__':query()
