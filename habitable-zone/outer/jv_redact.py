"""Remove ephemeral CADC routing components. Preserve velocities and all retrieval hashes."""
from jv_fetch import *
LOCK='92afd40b0c98a4b71bd9197ef8e07d478599cdde0c1612120179010e531c9959'
def stable(rows):
    import copy
    dst=copy.deepcopy(rows)
    note=[]
    for old,r in zip(rows,dst):
        if r['seal']!=LOCK:raise ValueError('registration')
        for x in r['access']:
            url=x['url'];parts=urllib.parse.urlsplit(url)
            if not transport.identical(r['uri'],url):raise ValueError('foreign location')
            x['url']='https://'+parts.hostname+'/'+r['uri']
        frozen=lambda z:sha(json.dumps({k:v for k,v in z.items()if k!='access'},sort_keys=True).encode())
        if frozen(old)!=frozen(r):raise ValueError('projection')
        note.append(dict(key=r['key'],star=r['star'],utc=r['utc'],night=r['night'],N_access=len(r['access']),
                     origin=' '.join(urllib.parse.urlsplit(x['url']).hostname for x in r['access']),
                     statuses=' '.join(str(x['status'])for x in r['access']),identity=frozen(r)))
    data=b''.join((json.dumps(y,sort_keys=True)+'\n').encode()for y in dst)
    if b'/minoc/'in data or b'~'in data:raise ValueError('temporary location')
    return data,note
def redact():
    raw=OBS/'headers.jsonl'
    if not raw.is_file()or raw.is_symlink():raise ValueError('missing raw receipt')
    dr,hn,h,idx=opened(LOCK);new,note=stable(h)
    src=json.loads((OBS/'receipt.json').read_bytes())
    if dig(raw)!=src['digest']or src['n']!=len(note):raise ValueError('truncated source')
    dest=JV/'sanitized';dest.mkdir(exist_ok=False)
    out=dest/'headers.jsonl.gz';out.write_bytes(gzip.compress(new,mtime=0))
    write(dest/'ids.csv.gz',note)
    digest=sha(new)
    rec=dict(src,raw_digest=src['digest'],digest=digest,bytes=len(new),packed=dig(out),
        mapping='After validating each public terminal route against the exact assigned product, replace its temporary path with hostname plus product identity. The resulting string is an identifier only. The public GET endpoint is in sp_fetch.RAVEN.',
        unchanged='All parsed fields, range hashes, UTC retrieval times and transport statuses unchanged. Identity hashes exclude the route field.')
    jwrite(dest/'receipt.json',rec)
    if stable([json.loads(s)for s in gzip.decompress(out.read_bytes()).splitlines()])!=(new,note):raise ValueError('redaction')
    print('PASS',len(note),src['digest'],digest)
if __name__=='__main__':redact()
