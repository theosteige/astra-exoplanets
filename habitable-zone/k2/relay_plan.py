"""Static search allocation on two exact K2 discoveries and two new TESS visits."""
from pathlib import Path
import json,gzip,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from relay_precision import KEYS
from relay_power import HERE,SOURCE,LIMITS
from block19_catalog import D,A,sha,read,pin,emit
from singlefold_catalog import table,CONTROL
from nearby_catalog import guard,sph
from imaged_access import save


PLAN=D/'relay'
OUT=Path('findings/relay')
PRIOR=D/'singlefold'
TIMES=(-16.,0.,1.5,3.,6.,9.,11.,13.)
MAPPING={'212744106':('178944100',46,4,4),'212817431':('203206043',91,2,3)}


def newer(x,root):
    details={}
    for name,file,k in [
        ('innerhosts','outer/innerhosts/identity.csv',('tic','source_id','ra16','dec16')),
        ('ultrafaint','outer/ultrafaint/roster.csv',('tic','source_id','ra16','dec16')),
        ('opal','ttv/opal/roster.csv',('TIC','GaiaDR3','ra','dec')),
        ('elongated','ttv/elongated/design.csv',(None,None,'ra','dec'))]:
        src=root/file
        q=table(src)
        if name=='innerhosts':assert set(q.tic)=={'12652442','207492082','219780306','322391844','428238233'}
        tid,g,u,v=k
        others=[]
        moving=('pmra'in q)and ('pmdec'in q)
        for dt in (TIMES if moving else (0.,)):
            z=q.copy()
            if moving:
                z[u]=q[u].astype(float)+pd.to_numeric(q.pmra,errors='coerce').fillna(0.)*dt/(3.6e6*np.cos(np.deg2rad(q[v].astype(float))))
                z[v]=q[v].astype(float)+pd.to_numeric(q.pmdec,errors='coerce').fillna(0.)*dt/3.6e6
            others.append(z)
        cat=pd.concat(others,ignore_index=True)
        minimum=[]
        for col in ('Gaia','source_id'):
            science=x.assign(Gaia=x[col],ra=x.ra16,dec=x.dec16)
            sep,duplicate,bad=guard(science,cat.copy(),(None,tid,g,u,v),400.,TIMES)
            assert not np.any(duplicate|bad)
            minimum.extend(sep)
        details[name]=dict(path=file,sha256=sha(src.read_bytes()),stars=len(q),proper_motion=moving,minimum_arcsec=float(min(minimum)),guard=400.)
    return details


def copy_tables():
    # Reproduction of the static feasibility work can use these snapshots.
    # The workspace guard lists were for allocation only.
    for local,label in [(HERE,'singlefold'),(Path('tmp/relay_more'),'extension')]:
        for name in ['disposition','guards','reservations','projected','tess']:
            body=(local/(name+'.csv')).read_bytes()
            pin(PLAN/label/(name+'.csv.gz'),gzip.compress(body,mtime=0))
        pin(PLAN/label/'audit.json',(local/'audit.json').read_bytes())
    for name in ('static','geometry','precision','preferred','alias_cases'):
        body=(HERE/(name+'.csv')).read_bytes()
        pin(PLAN/(name+'.csv.gz'),gzip.compress(body,mtime=0))


def build(root):
    assert not (OUT/'authorized.json').exists()
    x=read(HERE/'static.csv');f=read(HERE/'tess.csv')
    g=read(HERE/'projected.csv')
    p=read(HERE/'preferred.csv')
    s=p[(p.k2_rocky>.10)&(p.k2_small>.40)]
    assert set(s.epic)==set(KEYS)
    x=x[x.epic.isin(KEYS)].sort_values('epic').reset_index(drop=True)
    assert len(x)==2 and x.usable.all()and x.clear.all()and (x.guard_sep>315.+x['pad']).all()
    assert set(x.external_use)=={'forbidden'}and set(x.later)=={'reserved'}
    assert set(x.train)=={6}and set(x.test)=={17}
    # The earlier external-data prohibition remains in the prior protocol.
    # The new release can cover exactly the two listed SPOC products.
    fresh=newer(x,root)
    print('Latest',[(key,val['stars'],val['minimum_arcsec'])for key,val in fresh.items()])
    q=read(PRIOR/'products.csv')
    controls=set(map(str,CONTROL))
    take=q[q.epic.isin(set(KEYS)|controls)]
    assert len(take)==5 and set(take.source)=={'everest'}
    assert set(take[take.epic.isin(controls)].campaign)=={5}
    assert set(take[take.epic.isin(KEYS)].campaign)=={6}
    products=[]
    for a in take.itertuples():
        key=(a.epic,a.campaign)
        assert all(len(v)==64 for v in (a.SFF,a.FCOR))
        # Metadata sidecars only. Recheck source digests at time of use.
        k=json.loads((A/'everest_light'/f'{a.epic}_{a.campaign}.json').read_bytes())
        u=json.loads((A/'train'/f'{a.epic}_c{a.campaign}.txt.json').read_bytes())
        assert k['sha256']==a.FCOR and u['sha256']==a.SFF and u['mode']=='train'
        products.append(dict(epic=a.epic,campaign=a.campaign,role=a.role,
            FCOR=a.FCOR,FCOR_npz=k['npz'],SFF=a.SFF,FCOR_prefix=a.FCOR_prefix,SFF_text=a.SFF_text,
            FCOR_first=k['utc'],SFF_first=u['time']))
    cats=read(D/'peer/windows.csv')
    controls_k=cats[(cats.default==1)&cats.epic.isin(controls)]
    assert len(controls_k)==4
    q=[]
    for a in x.itertuples():
        tic,sector,cam,ccd=MAPPING[a.epic]
        assert tic==a.tid
        meta,=f[f.epic==a.epic].itertuples()
        assert meta.sector==sector and str(meta.tic)==tic
        geom=g[(g.epic==a.epic)&(g.sector==sector)]
        assert len(geom)==1 and int(geom.camera.iloc[0])==cam and int(geom.ccd.iloc[0])==ccd
        q.append(dict(epic=a.epic,tid=tic,sector=sector,file=meta.file,release=meta.release,
            mode='discovery',camera=cam,ccd=ccd,col=geom.col.iloc[0],row=geom.row.iloc[0]))
    assert sorted(g[g.epic=='212744106'].sector)==[46,91]
    assert sorted(g[g.epic=='212817431'].sector)==[91]
    y=g[(g.epic=='212744106')&(g.sector==91)].iloc[0]
    q.append(dict(epic=y.epic,tid=MAPPING[y.epic][0],sector=91,mode='ffi_reserve',camera=y.camera,ccd=y.ccd,col=y.col,row=y.row))
    fields='epic tid Gaia source_id tm_name ra16 dec16 pmra pmdec ra175 dec175 pmra4 pmdec4 G tm mag t r mass lum prv prg pmg pem dur_h blend nearest min_dg guard_sep ruwe ipd plx eplx Kmag Jmag train test'.split()
    samples=x[fields].copy()
    samples['sector']=samples.epic.map({e:k[1]for e,k in MAPPING.items()})
    samples['role']='discovery';samples['C17']='reserved';samples['others']='forbidden'
    copy_tables()
    save(PLAN/'latest.json',fresh)
    emit(PLAN/'sample.csv',samples)
    emit(PLAN/'known.csv',controls_k)
    emit(PLAN/'k2.csv',pd.DataFrame(products))
    emit(PLAN/'tess.csv',pd.DataFrame(q))
    save(PLAN/'coverage.json',dict(k2_campaign_dates=LIMITS,source=SOURCE,
      two_minute='Product start inferred from the YYYYDDDhhmmss token in the previously indexed filename. No epoch data read.'))
    print(samples[['epic','tid','t','r','prv','sector','guard_sep']].round(3).to_string(index=False))


if __name__=='__main__':build(Path(sys.argv[1]))
