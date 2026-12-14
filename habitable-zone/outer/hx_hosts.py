"""Preliminary source identities, stellar aliases and public claims for HIRES candidates."""
from hx_match import *
from sp_names import URL
import tt_public,tt_reports
PUB=HXR/'public'
IDS0=['GJ3470','HIP1532','HIP74981','HD207897','HD144872','HIP109980','HIP48411','HIP91605','HIP10337','HIP29052']
def proposed():
    mask=read(HXR/'guard.csv.gz')
    return [next(x for x in mask if x['target_name']==k)for k in IDS0]
def query(tag,site,params):
    check();PUB.mkdir(exist_ok=True)
    f=PUB/(tag+'.csv.gz');receipt=PUB/(tag+'.json')
    if receipt.is_file():
        if raw(receipt)['output']!=dig(f):raise ValueError('old')
        return read(f)
    d,b=get(site,params,50)
    if d.get('status')!=200:raise ValueError(d.get('status'))
    rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    if not rows:raise ValueError('empty')
    write(f,rows);jwrite(receipt,dict(d,output=dig(f),count=len(rows)));time.sleep(1.5)
    return rows
def research():
    a=proposed();keys=['Gaia DR3 '+q['source_id']for q in a]+['2MASS J'+q['tm']for q in a if q['tm']]
    def adql(tag,sql):return query(tag,URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
    sql='SELECT TOP 100 i.id,b.oid,b.main_id,b.otype,b.sp_type,b.nbref,d.ids FROM ident AS i JOIN basic AS b ON b.oid=i.oidref JOIN ids AS d ON d.oidref=b.oid WHERE i.id IN ('+','.join("'"+k+"'"for k in keys)+')'
    stars=adql('simbad',sql);oids=sorted(set(r['oid']for r in stars))
    sql='SELECT TOP 20000 b.oid,b.main_id,r.bibcode,r.doi,r.title FROM basic AS b JOIN has_ref AS h ON b.oid=h.oidref JOIN ref AS r ON h.oidbibref=r.oidbib WHERE b.oid IN ('+','.join(oids)+')'
    refs=adql('references',sql)
    cols='pl_name,hostname,gaia_dr3_id,tic_id,hd_name,hip_name,ra,dec,sy_pmra,sy_pmdec,st_mass,st_rad,st_teff,st_rotp,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_tranmid,pl_tranmiderr1,pl_orbtper,pl_orbtpererr1,pl_orbeccen,pl_orblper,pl_rvamp,pl_rvamperr1,pl_bmasse,pl_bmassprov,pl_rade,pl_refname,rv_flag,tran_flag,default_flag'
    con=' OR '.join('(ra between %.7f and %.7f AND dec between %.7f and %.7f)'%(num(x['ra16'])-.19,num(x['ra16'])+.19,num(x['dec16'])-.1,num(x['dec16'])+.1)for x in a)
    q=query('known',PUBURL,dict(query='SELECT '+cols+' FROM ps WHERE '+con,format='csv'))
    print('static records',len(stars),len(refs),len(q),flush=True)
    out=[];objects=[];f=PUB/'claims.json';report=raw(f)if f.is_file()else{}
    for j,t in enumerate(a):
        z=[x for x in stars if x['id']=='Gaia DR3 '+t['source_id']or x['id']=='2MASS J'+t['tm']]
        if len({x['oid']for x in z})!=1:raise ValueError('ambiguous')
        aliases=z[0]['ids'];tics=set(t['tic'].split())|{x.split()[-1]for x in aliases.split('|')if x.startswith('TIC ')}
        p=[x for x in q if x['default_flag']=='1'and dist(pos(t,2000.),sky(x))<100.]
        print(t['target_name'],z[0]['main_id'],tics,[r['pl_name']for r in p],flush=True)
        out.append(dict(**t,all_tics=' '.join(sorted(tics)),main_id=z[0]['main_id'],oid=z[0]['oid'],aliases=aliases,
                        planets='|'.join(r['pl_name']for r in p),periods=' '.join(r['pl_orbper']for r in p)))
        for tic in sorted(tics):
            if not tic.isdigit():raise ValueError('tic')
            if tic not in report:
                try:v=tt_public.project(tic)
                except Exception as e:
                    if '429'in str(e):raise RuntimeError('rate limit')
                    print('ExoFOP failure',tic,type(e).__name__);continue
                report[tic]=dict(star=t['target_name'],**v);jwrite(f,report);time.sleep(1.5)
            names={*aliases.split('|'),t['target_name'],*report[tic].get('host','').split(', ')}
            objects.extend(dict(tic=tic,name=k)for k in sorted(names)if k)
    write(HXR/'priority.csv',out);write(PUB/'objects.csv',objects)
    tics=sorted({int(x['tic'])for x in objects});fields=['tceid','tic','period','period_err','table']
    matches=pq.read_table(H/'data/index/events.parquet',columns=fields,filters=[('tic','in',tics)],use_threads=False).to_pylist()
    if matches:write(PUB/'tces.csv',matches)
    jwrite(PUB/'tce.json',dict(utc=now(),matches=len(matches),projections=fields,tics=tics))
    if not (PUB/'reports.json').exists():tt_reports.V=PUB;tt_reports.run()
if __name__=='__main__':research()
