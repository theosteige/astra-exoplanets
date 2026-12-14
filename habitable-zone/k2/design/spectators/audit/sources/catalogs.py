"""Static catalog-only cone plan, immutable including rejected neighbors and re-used coverage."""
from pathlib import Path
import sys,gzip,json,shutil,time
import pandas as pd
from acquire import session,sha,stamp
from compacts_headers import keep,blob
from interlock_field import one,raw,review
from block19_catalog import emit
P=Path('tmp/spectators')
FIELDS={
    'gaia':('I/355/gaiadr3','Source RA_ICRS DE_ICRS Plx e_Plx pmRA pmDE Gmag BP-RP RUWE IPDfmp NSS VarFlag'),
    'vsx':('B/vsx/vsx','Name RAJ2000 DEJ2000 Type max min')
}
MIRRORS=['https://vizier.'+u+'/viz-bin/asu-tsv'for u in ('idia.ac.za','cfa.harvard.edu','cds.unistra.fr','idia.ac.za')]
RULE=P/'catalog_plan.json'
def capacity():
    assert shutil.disk_usage('.').free>9.3*2**30+5*2**20
    assert sum(p.stat().st_size for p in P.rglob('*')if p.is_file())<12*2**20
def snapshot():
    src=[P/n for n in ['storage.txt','census.py','setup.py','guard.py','filter_roles.py','chronology.py','catalogs.py','inputs.json','nominees.csv','member.csv','directions.csv','guard.csv','guarded.csv','strata.csv','accepted.csv','prospective.csv','tess_roles.csv','tess_footprint.csv','tess_history.json','tess_receipts_full.csv']]
    src+=[Path('interlock_field.py'),Path('design/interlock/registration.json'),Path('design/interlock/audit/sources/allocate.py')]
    x=pd.read_csv(P/'accepted.csv',dtype={'epic':str,'Gaia':str,'tid':str,'center':str})
    y=pd.read_csv(P/'prospective.csv',dtype={'epic':str,'Gaia':str,'tid':str})
    n=pd.read_csv(P/'nominees.csv',dtype={'epic':str})
    assert 0<len(y)<=9 and len(n)==9 and x.epic.is_unique
    assert set(x[x.primary].epic)==set(y.epic) and set(y.epic)<=set(n.epic)
    assert x.dtarget.ge(150.).all()and x.dgroup.lt(150.).all()
    assert (x.admit&x.group_admit&x.primary.eq(x.epic.eq(x.center))).all()
    assert x.TESS.eq('forbidden').all()and x.other_external.eq('forbidden').all()
    assert x.train.isin([5,6]).all()and x.test.isin([17,18]).all()
    t=x[x.primary].set_index('epic').loc[y.epic].reset_index()
    return dict(stars=list(t.epic),source_digests={str(p):sha(p.read_bytes())for p in src},
       fields=FIELDS,mirrors=MIRRORS,radius_arcsec=430,minimum_delay_s=2.45,scope='Static catalogs only. No K2, TESS, other observatory measures or epoch products. Retain the same astrometric, flux and variable exclusions as in Interlock.'),t
def lock():
    capacity()
    dat,t=snapshot()
    if not RULE.exists():keep(RULE,blob(dict(utc=stamp(),**dat)))
    assert blob(dat)==blob({n:v for n,v in json.loads(RULE.read_bytes()).items()if n!='utc'})
    print(sha(RULE.read_bytes()),len(t),'primaries')
def run(key):
    capacity()
    plan,t=snapshot()
    assert sha(RULE.read_bytes())==key
    assert blob(plan)==blob({n:v for n,v in json.loads(RULE.read_bytes()).items()if n!='utc'})
    for r in t.itertuples():
        for tag,(tab,cols)in FIELDS.items():
            p=P/f'fields/{tag}_{r.epic}.tsv.gz'
            if p.exists():raw(P/'fields',tag,r.epic);continue
            params={'-source':tab,'-out.max':'6000','-out':','.join(cols.split()),'-c':'%.9f %+.9f'%(r.ra16,r.dec16),'-c.rs':'430'}
            for j,url in enumerate(MIRRORS):
                failed=P/f'fields/failures/{tag}_{r.epic}_{j}.json'
                if failed.exists():continue
                time.sleep(2.45+1.25*j);capacity()
                meta=dict(epic=r.epic,tag=tag,url=url,params=params,start=stamp(),plan_sha256=key)
                try:
                    with session().get(url,params=params,timeout=(10,30),allow_redirects=False,stream=True)as req:
                        meta.update(status=req.status_code)
                        data=req.raw.read(1500001,decode_content=True)
                    meta.update(sha256=sha(data),size=len(data))
                    if len(data)>1500000 or meta['status']!=200 or b'#ERROR'in data or b'QUERY_STATUS=ERROR'in data or b'#RESOURCE'not in data:raise ValueError('transport_or_query')
                except Exception as exc:
                    keep(failed,blob(dict(**meta,error=type(exc).__name__,end=stamp())))
                    print(r.epic,tag,'failed',j,flush=True);continue
                keep(p,gzip.compress(data,mtime=0));keep(p.with_suffix('.json'),blob(dict(**meta,end=stamp())))
                out=raw(P/'fields',tag,r.epic)
                print(r.epic,tag,len(out),flush=True);break
            if not p.exists():print('Required catalog unavailable',r.epic,tag,flush=True)
    rows0,edits=review('spectators',P)
    assert len(rows0)==len(t)
    emit(P/'field.csv',rows0);emit(P/'amplitudes.csv',edits)
    print('Static clear',list(rows0[rows0.clear].epic))
if __name__=='__main__':
    if sys.argv[1:]==['--lock']:lock()
    elif len(sys.argv)==3 and sys.argv[1]=='--fetch-static':run(sys.argv[2])
    else:raise RuntimeError('Use --lock or --fetch-static with digest')
