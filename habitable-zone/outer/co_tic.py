"""Static TIC-8.2 stellar metadata for unreserved aggregate labels."""
from co_query import *
VTAP='https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync'
def request(q,limit):
    d,b=get(VTAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=str(limit)),60)
    if d.get('status')==429:raise RuntimeError('rate limit')
    if d.get('status')!=200 or b.strip().startswith(b'<'):return d,[]
    a=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    if len(a)>=limit:raise ValueError('truncated')
    return d,a
def schema():
    f=C/'tic_schema.csv'
    if f.exists():return
    q="SELECT table_name,column_name,unit,description FROM TAP_SCHEMA.columns WHERE table_name like '%IV/39/tic82%'"
    d,a=request(q,500)
    if a:write(f,a);d['extracted']=dig(f)
    jwrite(f.with_suffix('.json'),d);print(d.get('status'),len(a),list(a[0])if a else d.get('error'))
if __name__=='__main__':schema()
