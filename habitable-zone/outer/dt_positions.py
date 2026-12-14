"""Sky labels and astrometry only. No observation identifiers, dates, spectra, fluxes or velocities."""
from dt_static import *
from sp_meta import CADC,FROM,PUB
from sp_names import URL
def static(name,url,q):
    f=U/(name+'.csv.gz');g=f.with_suffix('.json')
    if (U/'time_lock.json').exists():raise ValueError('locked')
    if g.exists():
        obj=json.loads(g.read_bytes())
        if obj['query']!=q or not f.exists()or dig(f)!=obj['output']:raise ValueError('receipt')
        return read(f)
    params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
    d,b=get(url,params,65)
    if d.get('status')!=200 or not b.strip()or b.startswith(b'<'):
        jwrite(g,dict(d,query=q));print(name,d.get('status'));raise RuntimeError('cooldown'if d.get('status')==429 else 'transport')
    v=[{k.lower():w for k,w in x.items()}for x in csv.DictReader(io.StringIO(b.decode('utf-8-sig')))]
    if not v:raise ValueError('empty')
    write(f,v);jwrite(g,dict(d,query=q,output=dig(f),count=len(v)));time.sleep(2.)
    return v
def run():
    r=read(U/'stars.csv')
    cond=','.join("'"+k+"'"for x in r for k in ['Gaia DR3 '+x['source_id'],'2MASS J'+x['tm']])
    q="SELECT TOP 40 i.id,b.oid,b.main_id,b.otype,b.sp_type,b.nbref,a.ids FROM ident AS i JOIN basic AS b ON b.oid=i.oidref JOIN ids AS a ON a.oidref=b.oid WHERE i.id IN ("+cond+")"
    sim=static('simbad',URL,q);keys=sorted(set(int(z['oid'])for z in sim));assert len(keys)==2
    print([(z['id'],z['main_id'],z['sp_type'],z['nbref'])for z in sim])
    q="SELECT TOP 15000 b.oid,b.main_id,r.bibcode,r.doi,r.title FROM basic AS b JOIN has_ref AS h ON b.oid=h.oidref JOIN ref AS r ON h.oidbibref=r.oidbib WHERE b.oid IN ("+','.join(map(str,keys))+")"
    refs=static('refs',URL,q);print(len(refs))
    # Grouped footprint of all labels in each 400 arcsec guard. 0.12 degrees = 432 arcsec.
    cond=' OR '.join("CONTAINS(CENTROID(p.position_bounds),CIRCLE('ICRS',"+x['ra16']+","+x['dec16']+",0.12))=1" for x in r)
    q="SELECT o.target_name, COUNT(DISTINCT o.obsID) AS n_obs,"+', '.join(f+"(COORD"+str(i)+"(CENTROID(p.position_bounds))) AS c"+str(i)+f.lower() for i in [1,2]for f in ['MIN','AVG','MAX'])+FROM+"WHERE "+PUB+" AND ("+cond+" OR o.target_name IN ('Gl445','TOI2120')) GROUP BY o.target_name"
    seen=static('fields',CADC,q);print(seen)
if __name__=='__main__':run()
