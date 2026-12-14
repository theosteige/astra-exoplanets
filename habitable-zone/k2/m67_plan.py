"""Verify discovery sample and neighboring guards without requesting any time series."""
from pathlib import Path
import json
import sys
import gzip
import numpy as np
import pandas as pd
from acquire import A,D,sha,sample,product
from catalog_superstamps import OUT as STATIC
from nearby_catalog import pin,guard
from precision_catalog import active_rosters,TIMES
from singlefold_catalog import visits,table,KEYS

SOURCES=(211418902,211420214,211424321)
CONTROLS=(212072539,212154564)
DEST=D/'m67'
ROOT='https://archive.stsci.edu/hlsps/'
STAMP='83f2ca3f6d798af34471b59463006e2d60b23079b2a7a00a652037d23d299a82'


def save(name,frame):
    pin(DEST/(name+'.csv'),frame.to_csv(index=False,float_format='%.13g',lineterminator='\n').encode())


def stars():
    base=STATIC/'sha256.json';assert sha(base.read_bytes())==STAMP
    for k,v in json.loads(base.read_bytes()).items():assert sha(Path(k).read_bytes())==v
    m=pd.read_csv(STATIC/'sensitivity.csv',dtype={k:str for k in KEYS[:3]}).head(3)
    v=pd.read_csv(STATIC/'verified.csv',dtype={k:str for k in KEYS[:3]})
    q=m.merge(v[['epic','tid','Gaia','pmra','pmdec','psf_sep','psf_id','channel','any_guard','extra']],
              on=['epic','tid','Gaia'],validate='one_to_one')
    assert tuple(map(int,q.epic))==SOURCES
    assert q.projected.all()and q.psf5.all()and q.c5.all()and q.c16.all()and q.c18.all()
    assert not q.any_guard.any()and not q.extra.any()
    assert not set(SOURCES)&set(sample())
    for c in (5,16,18):
        ids=gzip.decompress((STATIC/f'k2sff_{c:02}.txt.gz').read_bytes()).decode().splitlines()
        assert all(ids.count(e)==1 for e in q.epic)
    return q


def audit(pre,root):
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    DEST.mkdir(exist_ok=True,parents=True)
    m=stars();current=visits(root);checks=[];summary={}
    for p in A.rglob('*'):
        assert not any(str(e)in str(p.relative_to(A))for e in SOURCES),str(p)
    def use(label,y,cols,limit,p=None):
        sep,dup,veto=guard(m,y.copy(),cols,limit,TIMES)
        summary[label]=dict(n=len(y),sha256=sha(p.read_bytes())if p else None,limit=limit)
        for e,d,b,z in zip(m.epic,sep,dup,veto):
            checks.append(dict(epic=e,source=label,arcsec=d,duplicate=b,reject=z))
        assert not veto.any(),label
    use('prior_k2',current,KEYS,105.)
    for name,f,lim,cols in active_rosters(root):
        k=name.startswith('K2')or name.startswith('controls')or name=='outerK2'
        use(name,table(f,cols),cols,105. if k else 300.,f)
    for label,path in [('K2extra',D/'external/sample.csv'),('K2single',D/'singlefold/sample.csv'),
                       ('K2coherent',D/'coherent/sample.csv')]:
        use(label,table(path,KEYS),KEYS,105.,path)
    for label,path in [('north','north/tables.csv'),('more','extension/deeper/stars.csv'),
                       ('giant','giant/stars.csv'),('mt','mt/stars.csv')]:
        f=root/'outer'/path
        cols=(None,'tic',None,'ra','dec')
        use(label,table(f,cols),cols,300.,f)
    q=root/'outer/quiet';ids=table(q/'tables.csv');hosts=table(q/'hosts.csv')
    z=hosts[hosts.host.isin(ids.host)].copy()
    z['tic']=z.tic.str.replace('TIC ','',regex=False);z['gaia']=z.gaia.str.split().str[-1]
    use('quiet',z,(None,'tic','gaia','ra','dec'),300.,q/'tables.csv')
    f=pre/'data/index/targets.parquet'
    y=pd.read_parquet(f,columns=['tic','ra','dec'])
    ids={p.stem for group in ('prep','lc','dv','tpf','focused','sparse')
         for p in (pre/'data'/group).iterdir()if p.stem.isdigit()}
    assert not set(m.tid)&ids
    use('TESSprior',y[y.tic.astype(str).isin(ids)],(None,'tic',None,'ra','dec'),300.,f)
    summary['TESSprior']['id_sha256']=sha(('\n'.join(sorted(ids))+'\n').encode())
    for i in range(3):
        dist,dup,bad=guard(m.iloc[[i]],m.drop(index=i).copy(),KEYS,105.,TIMES)
        assert not bad[0]
        checks.append(dict(epic=m.epic[i],source='peer',arcsec=dist[0],duplicate=dup[0],reject=bad[0]))
    frame=pd.DataFrame(checks)
    print(frame.sort_values('arcsec').head(12).to_string(index=False))
    save('guard',frame)
    save('prior_visits',current)
    pin(DEST/'context.json',(json.dumps(summary,indent=2)+'\n').encode())


def plan():
    q=stars()
    star=q[list(KEYS)+['pmra','pmdec','prv','prg','pem','mass','lum','G']].copy()
    star['t']=q.teff;star['r']=q.radius
    star['dur_h']=1.815*star.r*(star.prg/star.mass)**(1./3.)
    star['train']='5 18';star['test']='16';star['role']='discovery'
    star['c16_role']='reserved';star['external_use']='forbidden'
    old=pd.read_csv(D/'coherent/controls.csv',dtype={k:str for k in KEYS[:3]})
    assert tuple(map(int,old.epic))==CONTROLS
    old['G']=np.nan
    controls=old[star.columns].copy()
    for k in ('train','test'):controls[k]=controls[k].astype(str)
    assert controls.train.eq('5 18').all()and controls.c16_role.eq('spent').all()
    assert controls.role.eq('positive_control').all()and controls.external_use.eq('forbidden').all()
    files=pd.read_csv(D/'coherent/products.csv')
    rows=[]
    for r in pd.concat([star,controls],ignore_index=True).itertuples():
        e=int(r.epic)
        for c in (5,18):
            row=dict(epic=e,campaign=c,role=r.role,source='K2SFF',path=product(e,c),url=ROOT+product(e,c))
            h=files[(files.epic==e)&(files.campaign==c)]
            if e in CONTROLS:
                assert len(h)==1;row['sha256']=h.iloc[0].SFF
            else:
                assert not len(h);row['sha256']=''
            rows.append(row)
    save('sample',star);save('controls',controls);save('products',pd.DataFrame(rows))


if __name__=='__main__':
    if len(sys.argv)>1:audit(Path(sys.argv[1]),Path(sys.argv[2]))
    plan()
