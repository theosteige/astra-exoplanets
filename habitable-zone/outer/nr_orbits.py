"""Published orbital parameters for nuisance templates and positive controls, not observed epochs."""
from nr_time import *
def priors(tag,sql):
    if (N/'allocation.json').is_file():raise FileExistsError
    p=N/(tag+'.csv');m=p.with_suffix('.json')
    if m.exists():
        if not p.is_file()or dig(p)!=raw(m)['output']:raise ValueError('prior receipt')
        return read(p)
    d,b=get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',dict(query=sql,format='csv'),35)
    if d.get('status')!=200 or not b.strip()or b.lstrip().startswith(b'<'):
        jwrite(m,d);print(d.get('status'),b[:100]);return []
    z=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    if len(z)>50 or not z:raise ValueError('catalog')
    write(p,z);jwrite(m,dict(d,output=dig(p),catalogue_query=sql))
    return z
def run():
    fields='pl_name,hostname,gaia_dr3_id,tic_id,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_orbtper,pl_orbtpererr1,pl_orbtpererr2,pl_orbeccen,pl_orbeccenerr1,pl_orblper,pl_orblpererr1,pl_rvamp,pl_rvamperr1,pl_bmasse,pl_bmassprov,default_flag,pl_refname'
    a=priors('models','SELECT '+fields+" FROM ps WHERE tic_id IN ('TIC 73649615','TIC 404715018','TIC 471011166') AND default_flag=1")
    print([(x['pl_name'],x['pl_orbper'],x['pl_tranmid'],x['pl_orbtper'],x['pl_orbeccen'],x['pl_orblper'])for x in a])
    time.sleep(1.2)
    v=priors('toi210','SELECT tid,toi,pl_tranmid,pl_tranmiderr1,pl_orbper,pl_orbpererr1 FROM toi WHERE tid=141608198')
    print(v)
if __name__=='__main__':run()
