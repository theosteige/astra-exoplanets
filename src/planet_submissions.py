"""Audit every available individual solution, including unconsolidated submissions.
The project TOI and CTOI tables omit some periods reported in the target pages.
"""
from sparse_follow import *
import re
def refresh(tic):
    if int(tic)!=164767175:return exofop(tic)
    f='ref/tic164767175.json'
    return json.loads(document('https://exofop.ipac.caltech.edu/tess/target.php?id=164767175&json',Path(f),lambda b:b'"basic_info"'in b))
def collect():
    paths=list(sorted(Path('ref').glob('tic*[0-9].json')))
    if not Path('ref/tic164767175.json').exists():paths.append(Path('ref/hip8152_fop.json'))
    par=[];files=[];tx=[]
    for f in paths:
        if f.name!='hip8152_fop.json' and not re.match(r'^tic[0-9]+\.json$',f.name):continue
        tic=164767175 if f.name=='hip8152_fop.json' else int(f.stem[3:])
        dat=json.loads(f.read_text())
        url='https://exofop.ipac.caltech.edu/tess/target.php?id='+str(tic)
        z=dat.get('planet_parameters',[])
        source='unlabeled'
        p0=0
        for row in z:
            if 'prov' in row:source=row['prov_title'];continue
            rec={k:row.get(k,'') for k in ['name','toi','epoch','epoch_e','per','per_e','dep_p','dur','rad','pdate','puser','ptag','pnotes']}
            par.append(dict(tic=tic,group_source=source,**rec,url=url,snapshot=str(f)))
            p0+=1
        for row in dat.get('files',[]):
            rec={k:row.get(k,'') for k in ['fid','fname','ftype','fdesc','fdate','fplname','ftoi','ftag']}
            files.append(dict(tic=tic,**rec,url='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+str(row.get('fid'))))
        tx.append(dict(tic=tic,solutions=p0,tois=len(dat.get('tois',[])),ctois=len(dat.get('ctois',[])),files=len(dat.get('files',[])),
           url=url,snapshot=str(f),sha256=sha(f.read_bytes())))
    for name,rows in [('parameters',par),('files',files),('targets',tx)]:
        pd.DataFrame(rows).to_csv(Path('results')/f'submitted_{name}.csv',index=False)
    return pd.DataFrame(par)
def test():
    p=collect()
    d=p[p.tic==164767175]
    print('all HIP8152',d[['group_source','pdate','per','epoch']].to_string(index=False))
    a=p[(p.tic==123664207)&(pd.to_numeric(p.per,errors='coerce').between(79.029,79.032))]
    assert len(a)>0
    print('TOI-2493 prior',a[['per','epoch','pdate','ptag','pnotes']].to_string(index=False))
    print('earlier follow-up files for HIP:')
    f=pd.read_csv('results/submitted_files.csv')
    print(f[(f.tic==164767175)&(f.fdate>'2026-01-01')][['fid','fname','fdate']].to_string(index=False))
if __name__=='__main__':
    for x in sys.argv[1:]:
        if x.isdecimal():refresh(int(x))
    test()
