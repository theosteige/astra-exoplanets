"""Request stellar positions, mean broad-band colors and astrometry, no source epochs."""
from revisit_data import *
from get_lc import session
from astropy.coordinates import SkyCoord
from urllib.parse import urlencode
import math
import ext_tess_pixels as xp
from footprint import project
D=HERE/'fields'
def names():
    x=verify()[0].set_index('tic')
    ctr=pd.read_csv('survey/stars.csv')
    ctr=ctr[ctr.tic.isin(verify()[2].tic)].set_index('tic')
    cols=['source_id','ra16','dec16','pmra','pmdec','tmag']
    return pd.concat([x[cols],ctr[cols]])
def fetch(tic,g):
    D.mkdir(exist_ok=True,parents=True)
    path=D/f'{tic}.csv.gz'
    meta=D/f'{tic}.json'
    if meta.exists():
        m=json.loads(meta.read_bytes())
        assert m['sha256']==dig(path) and m['source_id']==str(g.source_id)
        return m
    cols="source_id,ref_epoch,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,duplicated_source"
    sql=f"SELECT TOP 5000 {cols} FROM gaiadr3.gaia_source WHERE 1=contains(point('ICRS',ra,dec),circle('ICRS',{g.ra16:.10f},{g.dec16:.10f},0.052778))"
    u="https://gea.esac.esa.int/tap-server/tap/sync?"+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
    r=session().get(u,timeout=(15,35));r.raise_for_status()
    t=pd.read_csv(io.BytesIO(r.content),dtype={'source_id':'str'})
    assert len(t)<5000 and t.source_id.nunique()==len(t) and set(cols.split(','))==set(t.columns)
    i=t.source_id==str(g.source_id);assert sum(i)==1,(tic,g.source_id)
    t['sep']=SkyCoord(t.ra.to_numpy(),t.dec.to_numpy(),unit='deg').separation(SkyCoord(g.ra16,g.dec16,unit='deg')).arcsec
    assert t.loc[i,'sep'].iloc[0]<.25
    t=t.sort_values('sep')
    assert t.iloc[0].source_id==str(g.source_id)
    data=gzip.compress(t.to_csv(index=False).encode(),mtime=0)
    save(path,data)
    doc=dict(url=u,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),tic=tic,source_id=str(g.source_id),mag=float(g.tmag),label=str(tic),bytes=len(r.content),raw=digest(r.content),sha256=dig(path),count=len(t),name='Gaia DR3',closest=float(t.iloc[1].sep) if len(t)>1 else None)
    save(meta,(json.dumps(doc,indent=1)+'\n').encode());return doc
def field(m):
    f=D/(str(m['tic'])+'.csv.gz');assert dig(f)==m['sha256']
    v=pd.read_csv(f,dtype={'source_id':'str'});assert v.source_id.iloc[0]==m['source_id']
    return v
def getmany(tics):
    a=names()
    for k in tics:
        try:
            r=next(a.loc[[k]].itertuples(index=False));v=fetch(k,r)
            print(k,v['count'],v['closest'],flush=True)
        except Exception as e:print('error',k,str(e)[:110],flush=True)
        time.sleep(.5)
def positions(k):
    m=json.loads((D/f'{k}.json').read_bytes());return m,field(m)
def geometry(k):
    x=verify()[0]
    if k in set(x.tic):
        table=pd.read_csv(HERE/'reserve.csv.gz')
        t=table[table.tic==k]
        assert set(t.sector)==cut(x[x.tic==k].iloc[0].available)
    else:
        control=verify()[2].set_index('tic').loc[k]
        a=names().loc[[k]].reset_index()
        t=project(a);t=t[t.sector.isin(cut(control.train))].sort_values('edge',ascending=False).drop_duplicates('sector')
    return t.sort_values('sector')
def jobs(k,limit=None):
    m,t=positions(k)
    jobs=[]
    for r in geometry(k).to_dict('records'):
        if limit and r['sector']not in limit:continue
        assert r['edge']>7
        ra,dec=xp.propagate(t,r['midpoint'])
        r.update(ra=float(ra[0]),dec=float(dec[0]))
        url="https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra:.8f}&dec={dec:.8f}&x=15&y=15&units=px&sector={sector}".format(**r)
        jobs.append(dict(**r,pixels=url,field=m['sha256']))
    return jobs
def optics(tics):
    d=HERE/'prf';d.mkdir(exist_ok=True)
    for k in tics:
        try:
            controls=set(verify()[2].tic)
            if k in controls:
                slots={52005579:{70,84},44898913:{107,108},271971130:{96,97,98},420112589:{84,85,86},235678745:{84,85},150428135:{96,97},198485881:{74,75}}
                J=jobs(k,slots[k])
            else:J=jobs(k)
            for j in J:
                assert j['sector']>=4
                s=d/(str(k)+'_'+str(j['sector'])+'.json')
                if s.exists():
                    a=json.loads(s.read_bytes());assert a['job']==j;continue
                psf,manifest=xp.response(j)
                save(s,(json.dumps(dict(job=j,prf=manifest),indent=1)+'\n').encode())
            print('ok',k,[j['sector']for j in J],flush=True)
        except Exception as e:print('error',k,str(e)[:140],flush=True)
if __name__=='__main__':
    tics=list(map(int,sys.argv[2:]))
    if not tics:tics=list(map(int,verify()[2].tic))+sorted(int(p.name)for p in (HERE/'native').glob('*')if p.is_dir())
    if sys.argv[1]=='fields':getmany(tics)
    if sys.argv[1]=='prf':optics(tics)

