"""Identify prior published systems without retrieving any archive date or observation."""
from uv_history import *
from sp_names import URL
import tt_public,tt_reports
SET=['GJ 433','GJ 180','GJ 357','GJ 821','GJ 160.2','GJ 855','GJ 27.1','GJ 422','GJ 891','GJ 911']
PUBLIC=UV/'public';PUBURL='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
def hosts():
    v=eligible();return [next(r for r in v if r['target_name']==q)for q in SET]
def check():
    if (UV/'time_lock.json').exists():raise FileExistsError
    PUBLIC.mkdir(exist_ok=True)
def project(tag,url,p):
    check();f=PUBLIC/(tag+'.csv.gz');rec=PUBLIC/(tag+'.json')
    if rec.exists():
        if not f.is_file()or raw(rec)['output']!=dig(f):raise ValueError('preserved previous reply')
        return read(f)
    d,b=get(url,p,45);st=d.get('status')
    if st!=200 or b.startswith(b'<')or not b.strip():jwrite(rec,d);raise RuntimeError((tag,st))
    a=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    if not a:raise ValueError('empty')
    write(f,a);jwrite(rec,dict(d,output=dig(f),rows=len(a)));time.sleep(1.2);return a
def query():
    z=hosts()
    keys=['Gaia DR3 '+r['source_id']for r in z]+['2MASS J'+r['tm']for r in z if r['tm']]
    con=','.join("'"+k+"'"for k in keys)
    sql="SELECT TOP 100 i.id,b.oid,b.main_id,b.otype,b.sp_type,b.nbref,d.ids FROM ident AS i JOIN basic AS b ON b.oid=i.oidref JOIN ids AS d ON d.oidref=b.oid WHERE i.id IN ("+con+")"
    a=project('simbad',URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
    oids=sorted(set(r['oid']for r in a))
    if len(oids)!=len(z):raise ValueError('SIMBAD identities')
    sql="SELECT TOP 25000 b.oid,b.main_id,r.bibcode,r.doi,r.title FROM basic AS b JOIN has_ref AS h ON b.oid=h.oidref JOIN ref AS r ON h.oidbibref=r.oidbib WHERE b.oid IN ("+','.join(oids)+")"
    refs=project('references',URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
    col='pl_name,hostname,gaia_dr3_id,tic_id,hd_name,hip_name,ra,dec,sy_pmra,sy_pmdec,st_mass,st_rad,st_teff,st_rotp,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_tranmid,pl_tranmiderr1,pl_orbtper,pl_orbtpererr1,pl_orbeccen,pl_orblper,pl_rvamp,pl_rvamperr1,pl_bmasse,pl_bmassprov,pl_rade,pl_refname,rv_flag,tran_flag,default_flag'
    con=' OR '.join('(ra between %.7f and %.7f AND dec between %.7f and %.7f)'%(num(x['ra16'])-.15,num(x['ra16'])+.15,num(x['dec16'])-.095,num(x['dec16'])+.095)for x in z)
    q=project('known',PUBURL,dict(query='SELECT '+col+' FROM ps WHERE '+con,format='csv'))
    print('IDs',len(a),'references',len(refs),'published fits',len(q),flush=True)
def roster():
    a=read(PUBLIC/'simbad.csv.gz');q=read(PUBLIC/'known.csv.gz');out=[]
    for j,z in enumerate(hosts()):
        sel=[r for r in a if r['id']in ('Gaia DR3 '+z['source_id'],'2MASS J'+z['tm'])]
        if len({x['oid']for x in sel})!=1:raise ValueError(z['target_name'])
        names=sel[0]['ids'];tics=set(z['tic'].split())|{x.split()[-1]for x in names.split('|')if x.startswith('TIC ')}
        if not tics or not all(k.isdigit()for k in tics):raise ValueError('tic')
        planets=[x for x in q if x['default_flag']=='1'and dist(sky(x),pos(z,2016.))<90.]
        primary=' '.join(sorted(tics))
        out.append(dict(id='u%02d'%j,**z,all_tics=primary,simbad=sel[0]['main_id'],oid=sel[0]['oid'],aliases=names,planets='|'.join(x['pl_name']for x in planets),published=' '.join(x['pl_orbper']for x in planets)))
    return out
def extras():
    check();z=roster();write(UV/'scope.csv',z);f=PUBLIC/'claims.json';report=raw(f)if f.is_file()else{};objects=[]
    for r in z:
        for tic in r['all_tics'].split():
            if tic not in report:
                try:v=tt_public.project(tic)
                except Exception as e:
                    print('failure',tic,type(e).__name__,flush=True)
                    if '429'in str(e):raise RuntimeError('cooldown')
                    continue
                report[tic]=dict(star=r['target_name'],**v);jwrite(f,report);time.sleep(1.4)
            v=report[tic];print(r['target_name'],r['simbad'],r['published'],tic,v['source'],v['files'],[k['per']for k in v['planet_parameters']][:5],flush=True)
        for tic in r['all_tics'].split():
            aliases={*r['aliases'].split('|'),r['target_name'],r['simbad'],*report.get(tic,{}).get('host','').split(', ')}
            objects.extend(dict(tic=tic,name=k)for k in sorted(aliases)if k)
    write(PUBLIC/'objects.csv',objects)
    path=H/'data/index/events.parquet';ids0={int(q['tic'])for q in objects};fields=['tceid','tic','period','period_err','table']
    pq0=pq.read_table(path,columns=fields,filters=[('tic','in',sorted(ids0))],use_threads=False).to_pylist()
    if pq0:write(PUBLIC/'tces.csv',pq0)
    jwrite(PUBLIC/'tce.json',dict(projection=fields,targets=len(ids0),utc=now(),records=len(pq0)))
    if not (PUBLIC/'reports.json').is_file():
        tt_reports.V=PUBLIC;tt_reports.run()
if __name__=='__main__':query();extras()
