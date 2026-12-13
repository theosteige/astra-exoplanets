"""Search public Keck instrument metadata by sky position and name."""
from field_archives import *
from astropy.io import fits
T=[28116365,356158613,80682484,63698669,197591675,119973835,177254988,96925186]
def meta(k,ids=T):
    v=pd.read_csv(ROOT/f'koa_columns_{k}.csv')
    cols=[f for f in 'koaid filehand instrume date_obs utdatetime progid koaimtyp airmass targname object propint filesize_mb ra dec exptime elaptime filter itime coadds camera progpi'.split() if f in v.column_name.to_list()]
    pts=[]
    for t in ids:
        FIELDS[t]=(None,None);a,d=field(t)
        if d < -44.:continue
        pts.append(f'(ra between {a-.021} and {a+.021} AND dec between {d-.014} and {d+.014})')
    q=f"SELECT TOP 3500 {','.join(cols)} FROM koa_{k} WHERE "+' OR '.join(pts)
    u=query('koa',q,f'bright_{k}',True)
    print(k,len(u),u.groupby('targname').size().head(15).to_dict(),flush=True)
def night():
    k='nirc2'
    v=pd.read_csv(ROOT/f'koa_columns_{k}.csv')
    cols=[f for f in 'koaid filehand instrume date_obs utdatetime progid koaimtyp airmass targname object propint filesize_mb ra dec exptime elaptime filter itime coadds camera progpi'.split() if f in v.column_name.to_list()]
    q=f"SELECT TOP 3500 {','.join(cols)} FROM koa_{k} WHERE date_obs='2021-08-28' ORDER BY utdatetime"
    u=query('koa',q,'night_20210828',True)
    print('night',len(u),u.groupby('targname').size().head(15).to_dict(),flush=True)
if __name__=='__main__':
    print(parallel(lambda f: f(),[night]+[lambda k=k:meta(k)for k in ['nirc2','hires','kpf']],2))
