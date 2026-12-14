"""IRSA ZTF catalogue metadata and count fields only. No observation rows."""
from nv_base import *
Z=Path('redcounts')
ENDPOINT='https://irsa.ipac.caltech.edu/TAP/sync'
def safe():
    if (Z/'time_lock.json').exists()or(Z/'allocation.json').exists():raise ValueError('sealed')
    Z.mkdir(exist_ok=True)
def look(label,sql,cols):
    safe();out=Z/(label+'.csv.gz');log=Z/(label+'.json')
    if log.exists():
        d=json.loads(log.read_bytes())
        if d['query']!=sql or d.get('output')and d['output']!=dig(out):raise ValueError('snapshot')
        return read(out)if out.exists()else []
    args={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':sql}
    info=dict(utc=now(),query=sql,endpoint=ENDPOINT);a=[]
    try:r=requests.get(ENDPOINT,params=args,timeout=(22,90),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
    except requests.RequestException as exc:
        info.update(error=type(exc).__name__);jwrite(log,info);print(info['error']);return []
    info.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content))
    if r.status_code==200 and not r.content.lstrip().startswith(b'<'):
        a=[{k.lower():v for k,v in row.items()}for row in csv.DictReader(io.StringIO(r.content.decode('utf-8-sig')))]
        if any(set(t)!=set(cols)for t in a):raise ValueError('projection')
        if a:write(out,a);info.update(output=dig(out),n=len(a))
    jwrite(log,info)
    if r.status_code==429:raise ValueError('cooldown')
    print(label,r.status_code,len(a),flush=True)
    return a
def dictionary():
    fields=['table_name','description'];cmd="SELECT "+','.join(fields)+" FROM TAP_SCHEMA.tables WHERE table_name LIKE '%ztf%' OR table_name LIKE '%ZTF%'"
    tables=look('catalogues',cmd,fields)
    print('tables',[(x['table_name'],x['description'][:45])for x in tables[:24]])
if __name__=='__main__':dictionary()
