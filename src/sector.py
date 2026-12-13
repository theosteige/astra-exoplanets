"""Build the 2-minute observation and data validation inventory using MAST manifests."""
from httpdata import *
from probe import S,jobs
import re
import pandas as pd,numpy as np
D=Path('data/index')
EXP=re.compile(rb'(tess([0-9]+)-s([0-9]+)-([0-9]{16})-([0-9]+)-[a-z]_lc.fits)')
def sector(n):
    k=n
    path=D/f's{k:04}.parquet'
    if path.exists():return
    f=document(S+f'tesscurl_sector_{k}_lc.sh',D/f'lc{k}.txt.gz',lambda b:b'_lc.fits' in b,gz=True)
    rows=EXP.findall(f)
    if not len(rows):raise ValueError(f[:300])
    u=pd.DataFrame(rows,columns=['file','stamp','sector','tic','release']).drop_duplicates()
    u['file']=u.file.str.decode('ascii')
    for c in ['sector','tic','release','stamp']:u[c]=u[c].astype('int64')
    assert u.tic.is_unique and u.sector.eq(k).all()
    u.to_parquet(path,index=False,compression='zstd')
    print('sector',k,len(u),u.file.iloc[0],flush=True)
def tce(name):
    path=D/'tce'/(name+'.gz')
    if path.exists():return
    d=document(jobs['tcemast']+name,path,lambda b:b'target' in b.lower() or b'tic' in b.lower(),gz=True)
    print(name,len(d),flush=True)
def obs():
    return pd.concat([pd.read_parquet(p) for p in sorted(D.glob('s????.parquet'))],ignore_index=True)
def run(mode):
    if mode=='sector':
        names=re.findall('href="tesscurl_sector_([0-9]+)_lc.sh"',Path('ref/scripts.dat').read_text())
        print(len(names),flush=True)
        names=sorted(set(int(x) for x in names if int(x)<500),reverse=True)
        print(parallel(sector,names,3))
    if mode=='tce':
        names=re.findall('href="([^"]+tcestats.csv)"',Path('ref/tcemast.dat').read_text())
        print(len(names),flush=True);print(parallel(tce,names[::-1],2))
if __name__=='__main__':run(sys.argv[1])

