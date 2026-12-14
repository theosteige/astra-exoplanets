"""Article catalog metadata and coordinate checks. No science measurements."""
from ma_guard import *
from collections import Counter
def main():
    if (M/'time_lock.json').exists()or(M/'schema_meta.json').exists():raise ValueError('protected')
    src=Path('../rv_coord/data/dace_harpn_meta.parquet')
    cols='target_name instrument_name target_catname ra_deg dec_deg has_rv'.split()
    rows=pq.read_table(src,columns=cols,use_threads=False).to_pylist()
    star,=read(M/'stars.csv')
    matches=Counter((x['target_name'],x['target_catname'])for x in rows if (abs(num(x['ra_deg'])-num(star['ra']))<.25 and abs(num(x['dec_deg'])-num(star['dec']))<.25)or '166620'in str(x.get('target_name'))+str(x.get('target_catname')))
    if matches:raise ValueError('DACE overlap')
    m=dict(utc=now(),source=src.name,columns=cols,n=len(rows),sha_identity=sha(json.dumps(rows,sort_keys=True,default=str).encode()),matches=len(matches))
    q="SELECT TOP 300 table_name,description FROM TAP_SCHEMA.tables WHERE table_name LIKE '%J/MNRAS/543/1974%' OR table_name LIKE '%J/MNRAS/525/1687%' OR description LIKE '%166620%' OR description LIKE '%GJ 706%'"
    info,b=get('https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),65)
    print(len(rows),m['matches'],info.get('status'),b[:380]);m.update(tap=info)
    if info.get('status')==200 and b.startswith(b'table_name,description'):(M/'tables.csv').write_bytes(b)
    jwrite(M/'schema_meta.json',m)
if __name__=='__main__':main()
