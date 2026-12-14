"""Single retry of schema-only TAP query with longer initial connection wait."""
from nv_base import *
M=Path('maunder')
def retry():
    p=M/'schema_retry.json'
    if p.exists()or(M/'time_lock.json').exists():raise ValueError('protected')
    prev=json.loads((M/'schema_meta.json').read_bytes())['tap']
    if prev.get('error')!='ConnectTimeout' or not prev['url'].startswith('https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?')or 'TAP_SCHEMA.tables' not in prev['url']:raise ValueError('retry')
    info=dict(url=prev['url'],utc=now())
    try:
        r=requests.get(info['url'],timeout=(45,70),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
        b=r.content;info.update(status=r.status_code,nbytes=len(b),sha256=sha(b))
        if r.status_code==200 and b.startswith(b'table_name,description'):(M/'tables.csv').write_bytes(b)
        print(r.status_code,b[:340])
    except requests.RequestException as e:info.update(error=type(e).__name__);print(info['error'])
    jwrite(p,info)
if __name__=='__main__':retry()
