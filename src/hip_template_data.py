"""Get one high-S/N ESPRESSO spectrum per stellar proxy from the public ESO archive.
No private data, proposals or access requests. Pick targets from a defined catalogue list.
"""
from hip_eso import *
TEMPLDIR=SP/'templates'
TEMPLDIR.mkdir(exist_ok=True)
def simbad():
    ids=['HD 10700','HD 40307','HD 85512','GJ 887','GJ 581','GJ 436','GJ 699','Proxima Cen','GJ 9827','HD 20794','HD 69830','HD 22496','HD 192310','GJ 514']
    q="SELECT id,main_id,ra,dec,sp_type,rvz_radvel FROM basic JOIN ident ON oid=ident.oidref WHERE id IN ("+','.join("'"+t+"'" for t in ids)+")"
    u='https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
    v=document(u,TEMPLDIR/'choices.csv',lambda b:b'main_id' in b[:200])
    return pd.read_csv(io.BytesIO(v))
def tap(q,tag):
    u='https://archive.eso.org/tap_obs/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='+quote(q)
    v=document(u,TEMPLDIR/(tag+'.csv'),lambda v:not v.lstrip().startswith(b'<') and b',' in v[:400])
    return pd.read_csv(io.BytesIO(v))
def columns():return tap("SELECT column_name,description FROM TAP_SCHEMA.columns WHERE table_name='ivoa.ObsCore'",'fields')
if __name__=='__main__' and 'list' in sys.argv:
    print(simbad().to_string(index=False));print(columns().column_name.str.cat(sep=' ')[:1450])


DEFAULT=['HD20794','HD40307','HD85512','GJ887','GJ699']
def choose(label):
    s=simbad()
    star=s[s.id.str.replace(' ','')==label].iloc[0]
    sql=f"""SELECT TOP 8 instrument_name,target_name,s_ra,s_dec,t_min,obs_id,obs_release_date,snr,em_res_power,access_url
    FROM ivoa.ObsCore WHERE instrument_name='ESPRESSO' AND dataproduct_type='spectrum'
    AND snr>25 AND em_res_power>120000 AND 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{star.ra},{star.dec},0.090))
    ORDER BY snr DESC"""
    a=tap(sql,'obs_'+label)
    if a.empty:print(label,'empty',flush=True);return
    row=a.iloc[0]
    print(label,star.sp_type,row.target_name,'snr',round(row.snr),row.em_res_power,flush=True)
    return row
def retrieve(label):
    row=choose(label)
    if row is None:return
    if (TEMPLDIR/f'{label}.fits').exists():return
    dest=TEMPLDIR/f'{label}.xml'
    if dest.exists():b=dest.read_bytes()
    else:b=document(row.access_url,dest,lambda a:b'VOTABLE' in a[:512])
    x=parse_single_table(io.BytesIO(b)).to_table().to_pandas()
    assert row.access_url.split('ID=')[-1]==x.ID.iloc[0]
    r=x[x.semantics=='#this'].iloc[0]
    assert r.access_url.startswith("https://dataportal.eso.org/dataPortal/file/") and r.content_length<8.e7
    buf=document(r.access_url,TEMPLDIR/f'{label}.fits',lambda a:a[:6]==b'SIMPLE' and len(a)==int(r.content_length))
    with fits.open(io.BytesIO(buf),checksum=True) as f:
        assert all(h.verify_checksum()!=0 and h.verify_datasum()!=0 for h in f)
        h=f[0].header
        print('ready',label,h.get('OBJECT'),h.get('ESO QC CCF RV'),h.get('PROG_ID'),h.get('SPEC_RES'),f[1].data[0]['WAVE'].size,flush=True)
if __name__=='__main__' and 'fetch' in sys.argv:
    print('failures',parallel(retrieve,sys.argv[2:] or DEFAULT,2))

