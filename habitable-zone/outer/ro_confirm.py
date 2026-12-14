"""Bind preflight identity receipts and late static spectator positions before D velocity access."""
from ro_release import *
SCOPE='cae55c8b5606202a420fce0bfde9471cc40208a23fb72f7d25504f7a33ac2cf2'
LATE=RO/'spectator_guard.csv'
def spectator():
    src=Path('../k2/tmp/spectators/nominees.csv');fields='epic tid Gaia ra dec pmra pmdec'.split()
    if dig(src)!='303c3018c6477a97792f1d5be1b0c350bb678d4f83e4959bb71e55410c09dea4':raise ValueError('guard')
    rows=csv_fields(src,fields)
    if len(rows)!=9:raise ValueError('number')
    years=(1991.25,2000.,2016.,2019.,2023.,2026.,2028.)
    r,d,m,n=[np.array([num(x[k])for x in rows])for k in fields[3:]]
    if not np.isfinite(r+d).all():raise ValueError('coordinates')
    u=np.nan_to_num(m)/3.6e6/np.cos(np.deg2rad(d));v=np.nan_to_num(n)/3.6e6
    out=[]
    for s in read(RO/'stars.csv'):
        sep=min(np.min(angle(s,r+u*(yr-t),d+v*(yr-t),e))for t in (2000.,2016.)for yr in years for e in years)
        match=sum(x['Gaia']==s['source_id']or x['tid']==s['tic']for x in rows)
        if sep<=400. or match:raise ValueError('late collision')
        out.append(dict(star=s['hostname'],hash=dig(src),file=str(src),n=len(rows),columns=' '.join(fields),minimum=sep,identity=match))
    return out
def guard():
    v=spectator()
    if LATE.exists()or CONF.exists():raise ValueError('advanced')
    write(LATE,v);print('spectators',min(x['minimum']for x in v))
def freeze():
    if CONF.exists()or DATA.exists()or RESULT.exists():raise ValueError('advanced')
    if canonical(spectator())!=read(LATE):raise ValueError('late')
    q=verify_base(SCOPE);good=[proof(x,SCOPE)for x in q['requests']]
    paths={BASE,LATE,Path('ro_confirm.py'),*PILOT.glob('*.csv.gz'),*PILOT.glob('*.json')}
    if len(paths)!=7:raise ValueError('preflight inventory')
    if any(p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())for p in paths):raise ValueError('paths')
    jwrite(CONF,dict(utc=now(),allocation=SCOPE,identity=good,authorization='Only exact 191 HARPS and 97 GJ 328 HARPS-N discovery labels and fields defined by RO. No test or X measurements.',files={str(p):dig(p)for p in sorted(paths)}))
    authorized(SCOPE,dig(CONF));print(dig(CONF))
if __name__=='__main__':
    if sys.argv[1]=='guard':guard()
    elif sys.argv[1]=='seal':freeze()
    elif sys.argv[1]=='verify':authorized(SCOPE,sys.argv[2])
    else:raise ValueError('scope')
