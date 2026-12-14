"""Receipt-bound C5+C18 access. C16 and every external observation remain closed."""
from pathlib import Path
from types import SimpleNamespace as NS
import io,sys,json,shutil,time
import numpy as np
import pandas as pd
from acquire import A,D,sha,stamp,session,sample
from pdc import disk,extract
from check_products import address
from coherent_data import offline
from nearby_catalog import pin
from latek_fetch import roster as late
from reseed_catalog import DEST,save,read

FOLD=Path('findings/reseed')
ARC=A/'reseed'
ASSIGNMENT='8b5018c45e4be25532161800dc0d763120d0d6ad8e5b823c210d5a8559cb7cb2'
EXCLUDED={211756629,211840179,211693763,211716629,211904757,211705744,211718187,
          211410771,211423671,211908826,211934092}
CONTROLS={212072539,212154564}
ACTIVE=None


def roster():
    path=DEST/'sample.csv';assert sha(path.read_bytes())==ASSIGNMENT
    x=read(path)
    assert len(x)==72 and x.epic.is_unique and x.tid.is_unique and x.source_id.is_unique
    assert set(x.role)=={'discovery'}and set(x.c16_role)=={'reserved'}
    assert (x.minimum_arcsec>=315.).all()
    control=read(D/'coherent/controls.csv');control['input']='pdc'
    assert set(control.epic.astype(int))==CONTROLS and set(control.c16_role)=={'spent'}
    closed=set(read(DEST/'c16.csv').epic.astype(int))
    assert (CONTROLS|EXCLUDED)<=closed and not closed.intersection(x.epic.astype(int))
    rows={}
    for row in pd.concat([x,control],ignore_index=True).itertuples():
        e=int(row.epic)
        assert row.train=='5 18' and row.test=='16' and row.external_use=='forbidden'
        r=late()[e] if row.input=='latek' else sample()[e]
        assert r.train==(5,18)and r.test==(16,) and str(r.tid)==row.tid
        rows[e]=NS(epic=e,control=e in CONTROLS,**{k:getattr(row,k)for k in
           'tid input r mass lum t prv prg pmg pem dur_h mag'.split()})
    assert len(rows)==74
    return rows


def raw_paths(e,c,r):
    assert e==r.epic and c in (5,18)
    if r.input=='pdc':return disk(e,c)
    p=A/'latek'/f'{e}_{c}.npz'
    return p,p.with_suffix('.json')


def ledger():
    rows=roster()
    lookup={}
    for k,path in [('pdc',D/'pdc_inputs.csv'),('latek',D/'latek/inputs.csv'),('sff',D/'inputs.csv')]:
        for row in read(path).itertuples():
            lookup[k,int(row.epic),int(row.camp if k=='latek' else row.code)]=row.sha256
    table=[]
    for e,r in rows.items():
        for c in (5,18):
            p,m=raw_paths(e,c,r)
            assert p.exists() and m.exists()
            z=json.loads(m.read_bytes())
            url=address(e,c,'mast')
            assert z['url']==url and z['epic']==e and z['camp']==c and z['sha256']==lookup[r.input,e,c]
            table.append(dict(epic=e,campaign=c,control=r.control,source=r.input,url=url,
                sha256=z['sha256'],size=z['size'],channel=z['channel'],npz=z['npz'],first_utc=z['utc'],
                restore_columns=r.input=='latek'))
    assert len(table)==148 and sum(v['restore_columns']for v in table)==38
    save('products.csv',pd.DataFrame(table))
    # These earlier timings are recorded as spent and cannot become confirmations.
    docs=[]
    for key,path in [('late','latek/trials.csv'),('fold','coherent/leaders.csv'),
                     ('aperture','coherent/apertures/screen.csv'),('original','pdc_triage/events.csv')]:
        frame=pd.read_csv(Path('findings')/path)
        for v in frame[frame.epic.isin(rows)].itertuples():
            docs.append(dict(epic=v.epic,source=key,sign=v.sign,first=getattr(v,'first',getattr(v,'tc',None)),
                p=getattr(v,'p',None),d=getattr(v,'duration',getattr(v,'d',None)),role='prior_discovery'))
    save('earlier_times.csv',pd.DataFrame(docs))
    surveys=[]
    for link in ['everest/trials.csv','everest2/trials.csv','coherent/trials.csv.gz','latek/trials.csv']:
        tab=pd.read_csv(Path('findings')/link).rename(columns={'period':'p'})
        times=tab[tab.epic.isin(rows)][['epic','sign','p','first','duration']].copy()
        times['source']=link;times['role']='prior_discovery'
        surveys.append(times)
    save('earlier_surveys.csv.gz',pd.concat(surveys,ignore_index=True))


def authorize(seal,online=False):
    global ACTIVE
    if not __debug__:raise ValueError('Assertions required')
    b=(DEST/'lock.json').read_bytes()
    assert sha(b)==seal
    plan=json.loads(b)
    for p,digest in plan['files'].items():
        assert sha(Path(p).read_bytes())==digest,p
    rows=roster();book=read(DEST/'products.csv')
    entries={(int(v.epic),v.campaign):v for v in book.itertuples()}
    assert len(entries)==len(book)==148 and set(entries)=={(e,c)for e in rows for c in (5,18)}
    assert sum(v.restore_columns for v in entries.values())==38
    if online:
        text=(FOLD/'release.txt').read_text()
        assert seal in text and '38'in text
    else:sys.addaudithook(offline)
    ACTIVE=seal,online,rows,entries
    return rows


def sources(e,c):
    if ACTIVE is None or c not in (5,18) or (e,c) not in ACTIVE[3]:
        raise ValueError('Only assigned discovery visits C5 and C18 are eligible')
    seal,online,rows,entries=ACTIVE
    row=entries[e,c];r=rows[e]
    assert row.source==r.input and row.restore_columns==(r.input=='latek') and row.url==address(e,c,'mast')
    old,meta=raw_paths(e,c,r)
    assert sha(old.read_bytes())==row.npz and json.loads(meta.read_bytes())['sha256']==row.sha256
    if not row.restore_columns:return old
    # Restore omitted columns from these exact already documented FITS files only.
    p=ARC/f'{e}_{c}.npz';m=p.with_suffix('.json')
    if not p.exists():
        if not online:raise FileNotFoundError(p)
        assert not m.exists() and shutil.disk_usage('.').free>12*1024**3+3*10**6
        for i in range(3):
            at=stamp()
            try:
                with session().get(row.url,timeout=(10,45))as response:
                    response.raise_for_status();raw=response.content
                break
            except Exception:
                if i==2:raise
                time.sleep(1.+i)
        done=stamp()
        assert sha(raw)==row.sha256 and len(raw)==row.size
        payload,header=extract(e,c,raw)
        assert header['channel']==row.channel
        with np.load(old,allow_pickle=False)as u,np.load(io.BytesIO(payload),allow_pickle=False)as y:
            keep=np.isfinite(y['TIME'])
            for key,col in [('t','TIME'),('f','PDCSAP_FLUX'),('q','SAP_QUALITY')]:
                assert np.array_equal(y[col][keep],u[key],equal_nan=True)
        record=dict(epic=e,campaign=c,seal=seal,url=row.url,sha256=row.sha256,first_utc=row.first_utc,
                    start_utc=at,end_utc=done,attempt=i+1,original_extract=row.npz,npz=sha(payload))
        pin(p,payload);pin(m,(json.dumps(record,indent=2)+'\n').encode())
    k=json.loads(m.read_bytes())
    assert k['seal']==seal and k['epic']==e and k['campaign']==c and k['sha256']==row.sha256
    assert k['original_extract']==row.npz and k['npz']==sha(p.read_bytes())
    return p


def bootstrap(seal):
    """Reacquire the signed old cache on a new machine, with no target substitution."""
    import latek_fetch,pdc
    rows=authorize(seal,True)
    for e,r in rows.items():
        for c in (5,18):
            entry=ACTIVE[3][e,c]
            p,m=raw_paths(e,c,r)
            assert entry.url==address(e,c,'mast')
            if not p.is_file() or not m.is_file():
                if p.exists()or m.exists():raise RuntimeError('Incomplete prior cache')
                if r.input=='latek':latek_fetch.source(e,c)
                else:pdc.retrieve_pdc(e,c)
            q=json.loads(m.read_bytes())
            assert q['sha256']==entry.sha256 and q['npz']==sha(p.read_bytes())==entry.npz


def restore(seal,online):
    rows=authorize(seal,online)
    logs=[]
    for e,r in rows.items():
        for c in (5,18):
            p=sources(e,c)
            if r.input=='latek':
                logs.append(json.loads(p.with_suffix('.json').read_bytes()))
                print(e,c,logs[-1]['sha256'],flush=True)
    assert len(logs)==38
    a=FOLD/'restored.json'
    if not a.exists():pin(a,(json.dumps(logs,indent=2)+'\n').encode())
    v=json.loads(a.read_bytes())
    assert [(x['epic'],x['campaign'],x['sha256'])for x in v]==[(x['epic'],x['campaign'],x['sha256'])for x in logs]


def data(e):
    values={}
    for c in (5,18):
        with np.load(sources(e,c),allow_pickle=False)as h:
            v={k:h[k]for k in h.files}
        s=v['TIME'];t=s[np.isfinite(s)]
        assert len(t)>1500 and np.all(np.diff(t)>0.)
        assert (2290.<t.min()<t.max()<2410.)if c==5 else(3400.<t.min()<t.max()<3575.)
        values[c]=v
    return values


if __name__=='__main__':
    if sys.argv[1]=='--ledger':ledger()
    elif '--bootstrap'in sys.argv:bootstrap(sys.argv[1])
    else:restore(sys.argv[1],'--restore'in sys.argv)
