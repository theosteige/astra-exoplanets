"""Static identity and bibliographic checks only. No epochs, spectra or measurements."""
from nv_base import *
SP=Path('spirou');PUBLIC=SP/'public'
URL='https://simbad.harvard.edu/simbad/sim-tap/sync'
def query(name,sql):
    out=PUBLIC/(name+'.csv.gz');meta=PUBLIC/(name+'.json')
    if out.exists():return read(out)
    if meta.exists():raise RuntimeError('Prior response preserved')
    m,b=get(URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),timeout=36)
    if m.get('status')!=200 or not b.strip()or b.startswith(b'<'):
        jwrite(meta,m);print(name,m.get('status'),b[:220]);return []
    rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    if not rows:raise ValueError('No identities')
    write(out,rows);jwrite(meta,dict(m,output=dig(out),n=len(rows)));return rows
def ids():
    stars=[x['star']for x in read(SP/'stars.csv')]
    data=[x for x in read(SP/'guard.csv')if x['target_name']in stars]
    keys=['Gaia DR3 '+z['source_id']for z in data]+['2MASS J'+z['tm']for z in data if z['tm']]
    cond=','.join("'"+k+"'"for k in keys)
    sql="SELECT TOP 40 i.id,b.oid,b.main_id,b.otype,b.sp_type,b.nbref,a.ids FROM ident AS i JOIN basic AS b ON b.oid=i.oidref JOIN ids AS a ON a.oidref=b.oid WHERE i.id IN ("+cond+")"
    rows=query('simbad_h',sql)
    for x in rows:print(x['id'],x['main_id'],x['otype'],x['sp_type'],x['nbref'])
    return rows
def bibliography():
    rows=ids();v=sorted(set(int(r['oid'])for r in rows));assert len(v)==7
    sql="SELECT TOP 15000 b.oid,b.main_id,r.bibcode,r.doi,r.title FROM basic AS b JOIN has_ref AS h ON b.oid=h.oidref JOIN ref AS r ON h.oidbibref=r.oidbib WHERE b.oid IN ("+','.join(map(str,v))+")"
    data=query('simrefs',sql);print(len(data),Counter(q['main_id']for q in data))
if __name__=='__main__':ids()
