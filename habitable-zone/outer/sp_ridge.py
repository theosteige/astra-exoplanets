"""Independent coordinate check on the later FFI-only roster, no photometry."""
from sp_time import *
def run():
    p=Path('../ttv/ridge/roster.csv');out=SP/'ridge.csv'
    if out.is_file():raise FileExistsError
    rows=[dict(ra16=r['ra'],dec16=r['dec'],pmra=r['pmra'],pmdec=r['pmdec'],tic=r['tic'],tic2=r['tic2'],source=r['source_id'])for r in read(p)]
    years=(2000.,2016.,2019.,2022.,2027.);pts=np.vstack([np.asarray([pos(x,yr)for x in rows])for yr in years])
    assert np.isfinite(pts).all()
    ids={q['source']for q in rows};tics={t for q in rows for k in ('tic','tic2')for t in re.findall(r'\d+',q[k])}
    result=[]
    for r in roster():
        if r['target_name']not in PLAN:continue
        sep,j=min((float(v),i)for yr in years for i,v in enumerate(dist(pts,pos(r,yr))))
        if sep<315. or set(r['tic'].split())&tics or r['source_id']in ids:raise ValueError('overlap')
        result.append(dict(star=r['target_name'],closest=rows[j%len(rows)]['source'],arcsec=round(sep,3)))
    write(out,result)
    jwrite(out.with_suffix('.json'),dict(source=dig(p),utc=now(),n=len(rows),result=dig(out)))
    print(len(rows),min(r['arcsec']for r in result))
if __name__=='__main__':run()
