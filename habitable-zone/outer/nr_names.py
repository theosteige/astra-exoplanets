"""SIMBAD and NASA host metadata, no spectra or individual observations."""
from nr_extra import *
from sp_names import URL
def getstatic(tag,url,params):
    lock();p=N/(tag+'.csv.gz');m=N/(tag+'.json')
    if m.exists():
        if not p.exists()or raw(m)['output']!=dig(p):raise ValueError('prior response')
        return read(p)
    d,b=get(url,params,40)
    if d.get('status')!=200 or not b.strip()or b.startswith(b'<'):
        jwrite(m,d);raise RuntimeError((tag,d.get('status'),b[:90]))
    a=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))));write(p,a);jwrite(m,dict(d,output=dig(p),rows=len(a)));return a
def names():
    a=choose()
    keys=['Gaia DR3 '+r['source_id']for r in a]+['2MASS J'+r['tm']for r in a if r['tm']]
    condition=','.join("'"+k+"'"for k in keys)
    sql="SELECT TOP 100 i.id,b.oid,b.main_id,b.otype,b.sp_type,b.nbref,d.ids FROM ident AS i JOIN basic AS b ON b.oid=i.oidref JOIN ids AS d ON d.oidref=b.oid WHERE i.id IN ("+condition+")"
    return getstatic('simbad',URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
def refs():
    v=sorted(set(int(x['oid'])for x in names()))
    sql="SELECT TOP 25000 b.oid,b.main_id,r.bibcode,r.doi,r.title FROM basic AS b JOIN has_ref AS h ON b.oid=h.oidref JOIN ref AS r ON h.oidbibref=r.oidbib WHERE b.oid IN ("+','.join(map(str,v))+")"
    return getstatic('references',URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
def nea():
    p='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    col='pl_name,hostname,gaia_dr3_id,tic_id,hd_name,hip_name,ra,dec,sy_pmra,sy_pmdec,st_mass,st_rad,st_teff,st_rotp,pl_orbper,pl_orbpererr1,pl_orbeccen,pl_rvamp,pl_rvamperr1,pl_bmasse,pl_bmassprov,pl_rade,pl_refname,rv_flag,tran_flag,default_flag'
    rows=[]
    a=choose()
    for i in range(0,len(a),9):
        con=' OR '.join('(ra between %.7f and %.7f AND dec between %.7f and %.7f)'%(num(x['ra16'])-.17,num(x['ra16'])+.17,num(x['dec16'])-.09,num(x['dec16'])+.09)for x in a[i:i+9])
        rows+=getstatic('known_%02d'%i,p,dict(query='SELECT '+col+' FROM ps WHERE '+con,format='csv'))
        time.sleep(1.3)
    return rows
def run():
    names0=names();data=refs();known=nea();print(len(names0),len(data),len(known),'refs')
    for r in choose():
        ids=[x for x in names0 if x['id']in ('Gaia DR3 '+r['source_id'],'2MASS J'+r['tm'])]
        matches=[x for x in known if dist(sky(x),pos(r,2016.))<120. and x['default_flag']=='1']
        print(r['target_name'],[x['main_id']for x in ids[:1]],[(x['pl_name'],round(num(x['pl_orbper']),3),round(num(x['pl_rvamp']),2))for x in matches])
if __name__=='__main__':run()
