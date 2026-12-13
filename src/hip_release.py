"""Make the portable HIP 8152 data release. Run from exoplanet/, without network."""
import json,hashlib,zipfile,shutil,time,sys
from pathlib import Path
import pandas as pd, numpy as np
from datetime import datetime,timezone
A=Path('release/HIP8152')
B=A/'measurements'
C=A/'tables'
O=Path('results/hip8152')
I=Path('data/hip8152')
for p in [B,C,A/'figures',A/'methods']:p.mkdir(parents=True,exist_ok=True)
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def copy(p,d):
    sub=Path(d)
    sub.parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(p,sub)
def measures():
    paths=[Path('data/lc/164767175')/f'{s:03d}.npz' for s in [3,30,97,107,108]]+[I/'observations'/'s0097_fast.npz']
    meta=[]
    for f in paths:
        h=json.loads(f.with_suffix('.json').read_text())
        assert sha(f)==h['extracted_sha256']
        fn=B/('s%03d_%03ds.npz'%(int(h['SECTOR']),round(h['TIMEDEL']*86400)))
        with np.load(f,allow_pickle=False) as a:
            np.savez_compressed(fn,**{k:a[k] for k in ['TIME','QUALITY','CADENCENO','PDCSAP_FLUX','PDCSAP_FLUX_ERR','SAP_FLUX','SAP_FLUX_ERR','SAP_BKG']})
        h['bundle_file']=fn.name
        h['bundle_sha256']=sha(fn)
        h['retrieved_utc']=datetime.fromtimestamp(h.pop('time'),timezone.utc).isoformat()
        del h['extracted_sha256']
        meta.append(h)
    (B/'sources.json').write_text(json.dumps(meta,indent=2)+'\n')
    r=pd.read_csv(O/'rv.csv')
    assert r.t.is_unique and len(r)==120
    d=pd.read_csv('ref/dace_hip8152.csv')
    st=d[d.source_product_file_ext=='POSTDRS_A'].sort_values('rjd')
    assert len(st)==26
    ex=[v for v in ['spectrum_id','rjd','rv','rv_err','date_night','source_product_file_ext','raw_file','ins_name','ins_mode','drs_version','drs_qc'] if v in d.columns]
    st[ex].to_csv(B/'dace_selection.csv',index=False)
    for pub in ['tks16','tks20']:
        v=pd.read_parquet('data/rv/'+pub+'.parquet')
        key='TKS' if pub=='tks20' else 'Name'
        a=v[v[key].str.replace(' ','',regex=False)=='HIP8152']
        a.to_csv(B/(pub+'_selection.csv'),index=False)
    copy(O/'rv.csv',B/'rv.csv')
    x=pd.read_csv('results/known.csv')
    x[x.tic==164767175].to_csv(B/'known.csv',index=False)
    copy('src/bls.cpp',A/'bls.cpp')
    copy('results/periods/main/164767175.csv',C/'discovery.csv')
    for x in ['lightcurve','shape','passages']:
        copy(O/'figdata'/(x+'.csv'), C/(x+'.csv'))
    print('Measurements',len(meta),'products',len(r),'velocities')
def freeze():
    for p in list(A.rglob('*')):
        if p.is_file() and (p.suffix in ['.so','.pyc','.dll','.dylib'] or p.name=='.DS_Store'):
            raise ValueError(f'Unexpected generated file in release: {p}')
    include=[p for p in sorted(A.rglob('*')) if p.is_file() and p.name!='SHA256SUMS']
    (A/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.relative_to(A).as_posix()}\n' for p in include))
    z=A.with_name('HIP8152.zip')
    with zipfile.ZipFile(z,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as f:
        for p in include+[A/'SHA256SUMS']:
            f.write(p,p.relative_to(A.parent))
    with zipfile.ZipFile(z) as f:
        assert f.testzip() is None
        assert all(p.startswith('HIP8152/') for p in f.namelist())
    (A.parent/'HIP8152.zip.sha256').write_text(sha(z)+'  HIP8152.zip\n')
    print('ZIP:',len(include)+1,'files',z.stat().st_size,'bytes',sha(z))
if __name__=='__main__':
    for x in sys.argv[1:]:
        if x=='measures':measures()
        elif x=='freeze':freeze()
        else:raise ValueError(x)

