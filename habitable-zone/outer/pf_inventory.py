"""Identify PFS references from NASA's planet-level tables, not time series."""
from nv_viz import *
F=Path('pfs')
def nasa(tag,query):
    path=F/(tag+'.csv.gz')
    if path.is_file():return read(path)
    d,b=get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',{'query':query,'format':'csv'},50)
    jwrite(F/(tag+'.json'),d)
    if not b or b.strip()[:1]==b'<'or d.get('status')!=200:print(tag,d.get('status'),b[:100]);return []
    path.write_bytes(gzip.compress(b,mtime=0));return read(path)
def run():
    n=nasa('nea_schema','select table_name,description from TAP_SCHEMA.tables')
    print('Archive tables',len(n),[x['table_name']for x in n if re.search('radial|velocity|spectrograph',x['description'],re.I)],flush=True)
    f=nasa('instrument_counts','select disc_instrument,count(*) as n from ps where default_flag=1 group by disc_instrument')
    print([x for x in f if re.search(r'pfs|finder|magellan|sophie|hpf|expres|ird|keck planet|kpf',x['disc_instrument'],re.I)],flush=True)
    c=('hostname,tic_id,hd_name,hip_name,gaia_dr3_id,ra,dec,sy_pmra,sy_pmdec,sy_dist,sy_vmag,sy_gaiamag,st_mass,st_rad,st_teff,st_rotp,'
       'pl_name,pl_orbper,pl_bmasse,pl_rvamp,pl_rvamperr1,pl_refname,tran_flag,rv_flag,disc_facility,disc_instrument,disc_year,default_flag')
    rows=nasa('pfs_refs','select '+c+" from ps where lower(disc_instrument) like '%pfs%' or lower(disc_instrument) like '%finder spectrograph%' or lower(disc_facility) like '%magellan%'")
    print('records',len(rows),'hosts',len(set(x['hostname']for x in rows)),'papers',len(set(bib(x)for x in rows)),flush=True)
if __name__=='__main__':run()
