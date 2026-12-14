"""Aggregate TAP row counts per target. No individual measurements or date projections."""
from gp_catalog import *
if __name__=='__main__':
    m=G/'counts.json'
    if m.exists()or(G/'time_lock.json').exists():raise ValueError('sealed')
    q='SELECT Target,COUNT(*) AS total FROM "J/A+A/677/A122/mjump" GROUP BY Target'
    r,b=get('https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC='4'),25)
    if r.get('status')==200:
        c=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
        if [k.lower()for k in c.fieldnames]!=['target','total']:raise ValueError('unexpected columns')
        v=list(c)
        if len(v)!=3 or sum(int(next(x for k,x in a.items()if k.lower()=='total'))for a in v)!=371:raise ValueError('tally')
        r['aggregate']=v;print(v)
    jwrite(m,r);print(r.get('status',r.get('error')))
