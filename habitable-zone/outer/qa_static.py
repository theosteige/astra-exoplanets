"""Gl 725 AB identity review. Keep components distinct, including previously confused field labels."""
from sj_guard import *
import sj_guard,sp_claims,prior_art
from sp_positions import dist
from uf_prior import report
QA=Path('joint725')
ID={'Gl725A':('359676790','2154880616774131840','J18427+596N','18424666+5937499','HD 173739','HIP 91768'),
    'Gl725B':('392572237','2154880616774131712','J18427+596S','','HD 173740','HIP 91772')}
def names():
    return {k:[f'Gl 725 {k[-1]}',f'GJ 725 {k[-1]}',*v[2:3],*v[4:]]for k,v in ID.items()}
def rows():
    gc=read(SP/'gcns.csv');q=[]
    for n,(tic,gaia,carm,tm,hd,hip) in ID.items():
        r=next(v for v in gc if v['source_id']==gaia)
        if r['tic']!=tic:raise ValueError('TIC')
        q.append(dict(target_name=n,source_id=gaia,tic=tic,ra16=r['ra'],dec16=r['dec'],pmra=r['pmra'],pmdec=r['pmdec'],
            parallax=r['parallax'],ruwe=r['ruwe'],G=r['phot_g_mean_mag'],tm=r['name_2mass']or ('HIP'+hip.split()[-1]),aliases='|'.join(names()[n])))
    return q
def static():
    if (QA/'time_lock.json').exists():raise ValueError('sealed')
    rr=rows();positions=[];ids=names()
    cat=pq.read_table('../rv_neon/data/carmenes_objects.parquet',columns='name carmenes_id ra dec'.split(),filters=[('carmenes_id','in',[v[2]for v in ID.values()])],use_threads=False).to_pylist()
    for row in cat:
        loc=vec(num(row['ra']),num(row['dec']))
        for h in rr:
            sp=dist(loc,pos(h,2000.))
            true=row['carmenes_id']==ID[h['target_name']][2]
            if true!=(sp<1.0):raise ValueError('J2000 mismatch '+str((row['name'],h['target_name'],sp)))
            positions.append(dict(**row,target=h['target_name'],sep2000=sp,same=int(true)))
    write(QA/'objects.csv',positions)
    d=[]
    for r in read(SP/'prior_positions.csv'):
        if r['target_name']not in ID:continue
        loc=vec(num(r['ra_deg']),num(r['dec_deg']))
        for h in rr:
            values={str(year):dist(loc,pos(h,year))for year in [2000,2016,2019,2020,2021,2022,2025]}
            d.append(dict(spirou=r['target_name'],ra=r['ra_deg'],dec=r['dec_deg'],target=h['target_name'],**values))
    write(QA/'companion.csv',d)
    sj_guard.SJ=QA;sj_guard.LABELS=ids;sj_guard.select=rows;sj_guard.NAMES_RV=list(ID)
    orig=sj_guard.additional
    def extra():
        yield from orig()
        yield 'SJ',read('spjoint/stars.csv')
    sj_guard.additional=extra;sj_guard.intersect()
def public():
    if (QA/'time_lock.json').exists():raise ValueError('sealed')
    a=rows();root=QA/'public';root.mkdir(exist_ok=True)
    sp_claims.PUBLIC=root;sp_claims.roster=rows
    sp_claims.orbital()
    prior_art.root=root;prior_art.linked=lambda *args:[]
    for t in a:
        tic=t['tic'];f=root/tic/'metadata.json'
        if not f.exists():
            try:prior_art.check(int(tic),t['target_name'])
            except Exception as exc:
                print('metadata',tic,type(exc).__name__,flush=True)
                if '429'in str(exc):raise
            time.sleep(1.2)
    c=QA/'claims.json'
    if not c.exists():jwrite(c,report(a,{t['tic']:names()[t['target_name']]for t in a}))
if __name__=='__main__':
    import sys
    if sys.argv[1]=='guard':static()
    elif sys.argv[1]=='public':public()
