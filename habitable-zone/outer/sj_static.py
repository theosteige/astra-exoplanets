"""Catalog only. Disambiguate northern Gl 617 and the eastern/western neighbors with proper motion."""
from sj_guard import *
from sp_positions import dist
from gx_schema import metadata
from pathlib import Path
import pandas as pd,pyarrow.parquet as pq
def table(path,names):
    return pq.read_table(path,columns=names.split(),use_threads=False).to_pylist()
def static():
    if (SJ/'time_lock.json').exists():raise ValueError('sealed')
    a=read(SJ/'stars.csv')
    fields=['source_id','ra','dec','ref_epoch','pmra','pmdec','parallax','parallax_error','ruwe','ipd_frac_multi_peak']
    links=['dr3_source_id','angular_distance','probable_match']
    q='SELECT '+','.join(['n.'+v for v in links]+['g.'+v for v in fields])+' FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS g ON n.source_id=g.source_id WHERE n.dr3_source_id IN ('+','.join(t['source_id']for t in a)+')'
    j=SJ/'dr4_post.json';f=SJ/'dr4_post.csv'
    if not j.exists():
        try:
            rr,meta=metadata(q,links+fields);write(f,rr);jwrite(j,dict(meta,output=dig(f)))
        except Exception as e:jwrite(j,dict(query=q,utc=now(),exception=type(e).__name__))
    if f.exists():print('static crosslinks',[(x['dr3_source_id'],x['source_id'],x['ruwe'])for x in read(f)])
    rv=H/'data/rv'
    choices=[
        ('CARMENES',table('../rv_neon/data/carmenes_catalog_hz.parquet','carmenes_id mass ra dec'),'carmenes_id','ra','dec'),
        ('CLS',table(rv/'cls2.parquet','CPS SimbadName _RA _DE'),'CPS','_RA','_DE'),
        ('RVBank',table(rv/'stars.parquet','name ra dec survey CPS'),'name','ra','dec'),
        ('NEA',read(SJ/'public/models.csv.gz'),'hostname','ra','dec')]
    found=[]
    for name,tbl,key,ra,dec in choices:
        used=set()
        for v in tbl:
            coord=vec(num(v[ra]),num(v[dec]));uid=v[key]
            if uid in used or not np.isfinite(coord).all():continue
            used.add(uid)
            gaps=np.array([min(dist(coord,pos(t,z))for z in [1997.,2000.,2016.,2025.])for t in a])
            j=np.argmin(gaps)
            if gaps[j]>400:continue
            u=a[j]
            found.append(dict(star=u['target_name'],bank=name,alias=uid,description=v.get('SimbadName')or v.get('survey')or v.get('gaia_dr3_id')or'',ra=v[ra],dec=v[dec],dmin=round(float(gaps[j]),3),main=bool(gaps[j]<12)))
    write(SJ/'sources_rv.csv',found)
    print('identities',[(r['star'],r['bank'],r['alias'],r['dmin'])for r in found if r['star']=='Gl617B'])
    ids=[int(k)for t in a for k in t['tic'].split()]
    hits=pq.read_table(H/'data/index/events.parquet',columns=['tic','tceid','period','period_err','table'],filters=[('tic','in',ids)],use_threads=False).to_pylist()
    if hits:write(SJ/'tces.csv',hits)
    print('public TCEs',len(hits))
if __name__=='__main__':static()
