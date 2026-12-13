"""Public SERVAL and DRS velocities with NZP corrections and activity values.
Perdelwitz et al. (2024) CDS J/A+A/683/A125. These spectra overlap the ESO DRS
catalog used in the first RV scan. Different pipelines do not add photons.
"""
from httpdata import *
import pandas as pd,numpy as np,io
F=Path('data/rv/rvbank2');F.mkdir(exist_ok=True)
CDS='https://cdsarc.cds.unistra.fr/ftp/J/A+A/683/A125/'
def fetch(file):
    b=document(CDS+file,F/file,lambda b:b[:2]==b'\x1f\x8b'if file.endswith('.gz')else b'Perdelwitz' in b)
    print(file,len(b),flush=True)
    if file.endswith('.gz'):
        n=sum(1 for x in gzip.GzipFile(fileobj=io.BytesIO(b)))
        print(file,'rows',n,flush=True)
if __name__=='__main__':print(parallel(fetch,sys.argv[1:],2))

from urllib.parse import quote
def viz(table=4):
    cols='recno Target RAJ2000 DEJ2000 BJD DRVmlcnzp e_DRVmlcnzp RVdrsnzp e_RVdrsnzp DRVmlc e_DRVmlc RVdrs e_RVdrs CRX dLW Halpha NaD1 NaD2 Flag FWHMDRS Contrast BIS SNRDRS BERV NZPmlc NZPdrs ExpTime Mask ProgID RHKp e_RHKp'.split()
    stem='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A+A/683/A125/table'+str(table)+'&-out.max=15000'
    u=stem+('&-out='+','.join(cols) if table==4 else '&-out.all')
    nt=252615 if table==4 else 3612
    def readblock(rg):
        lo,hi=rg
        n=hi-lo+1;f=F/f'table{table}_{lo}_{hi}.tsv.gz'
        core=table==4 and not f.exists()
        # Some records have malformed width/contrast/BIS fields, response truncated.
        src=u.replace(',FWHMDRS,Contrast,BIS,',',') if core else u
        if core:f=F/f'core{table}_{lo}_{hi}.tsv.gz'
        url=src+(f'&recno={lo}..{hi}' if table==4 else '')
        for j in range(3):
            try:
                b=document(url,f,lambda x:x.count(b'\n')>=n+25 and x.endswith(b'\n\n'),gz=True)
                v=pd.read_csv(io.BytesIO(b),sep='\t',comment='#',skip_blank_lines=True,dtype=str).iloc[2:].reset_index(drop=True)
                assert len(v)==n,(lo,hi,len(v),str(b[-140:]))
                if table==4:assert np.array_equal(np.sort(v.recno.astype(int)),np.arange(lo,hi+1))
                print('block',table,lo,hi,len(v),flush=True)
                return v
            except (requests.RequestException,ValueError,AssertionError) as ex:
                if j==0 and n>55 and table==4:
                    mid=(lo+hi)//2
                    return pd.concat([readblock((lo,mid)),readblock((mid+1,hi))],ignore_index=True)
                if j==2:raise
                print('retry',lo,j,repr(ex)[:100],flush=True)
    ranges=[(i,min(nt,i+14999))for i in range(1,nt+1,15000)]
    blocks=[]
    for lo,hi in ranges:
        if (F/f'table{table}_{lo}_{hi}.tsv.gz').is_file()or table==1:blocks.append((lo,hi))
        elif lo<150001:blocks.extend((x,min(x+4999,hi))for x in range(lo,hi+1,5000))
        else:blocks.append((lo,hi))
    ranges=blocks
    check=readblock(ranges[0])
    with ThreadPoolExecutor(2)as executor:d=pd.concat([check]+list(executor.map(readblock,ranges[1:])),ignore_index=True)
    d.columns=[k.strip()for k in d]
    assert len(d)==nt,(len(d),nt)
    for name in d:
        x=d[name].str.strip().replace('',np.nan)
        v=pd.to_numeric(x,errors='coerce')
        d[name]=v if v.notna().sum()==x.notna().sum()else x
    d.to_parquet(F/f'table{table}.parquet',index=False,compression='zstd')
    print('T',table,len(d),d.columns.tolist(),flush=True)
    return d
if __name__=='__main__' and len(sys.argv)==1:
    for idx in [4,1]:viz(idx)
