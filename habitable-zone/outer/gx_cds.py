"""Public table descriptions only for named late-M photometric surveys."""
from gx_schema import *
F=U/'imaging'
def run():
    safe()
    keys=['SPECULOOS','PINES','EDEN','TRAPPIST-South','Telescope for Habitable Exoplanets']
    fields=['table_name','description']
    q="SELECT TOP 500 "+','.join(fields)+" FROM TAP_SCHEMA.tables WHERE "+" OR ".join("description LIKE '%"+k+"%'"for k in keys)
    dst=F/'table_list.json'
    if dst.exists():raise FileExistsError('prior')
    m,b=get('https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),65)
    if m.get('status')==200 and b.strip()and not b.strip().startswith(b'<'):
        a=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
        if a:
            if any(set(t)!=set(fields)for t in a):raise ValueError('only catalogue descriptions allowed')
            dest=F/'table_list.csv.gz';write(dest,a);m.update(output=dig(dest),n=len(a));print('VizieR',len(a),[t['table_name']for t in a[:20]])
    else:print('error',m.get('status',m.get('error')))
    jwrite(dst,m)
if __name__=='__main__':run()
