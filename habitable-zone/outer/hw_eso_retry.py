"""One bounded retry of the same ESO aggregate using a longer connection wait."""
from hw_eso import *
def retry():
    m=HW/'eso_retry.json';f=HW/'eso_counts.csv';p=HW/'eso_counts.json'
    if m.exists()or f.exists()or(HW/'time_lock.json').exists():raise ValueError('sealed')
    a=json.loads(p.read_bytes())
    if a.get('error')not in ('ConnectTimeout','ReadTimeout') or not a['url'].startswith('https://archive.eso.org/tap_obs/sync?')or a['sql']!='SELECT '+FIELDS+','+GROUP+' FROM ivoa.ObsCore WHERE '+where()+' GROUP BY '+FIELDS:raise ValueError('scope')
    d=dict(utc=now(),url=a['url'],sql=a['sql'])
    try:
        r=requests.get(a['url'],timeout=(32,120),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
        b=r.content;d.update(status=r.status_code,sha256=sha(b),nbytes=len(b))
        if r.status_code==200 and b.strip()and not b.strip().startswith(b'<'):
            rows=[{k.lower():val for k,val in t.items()}for t in csv.DictReader(io.StringIO(b.decode('utf-8-sig')))]
            if not rows or len(rows)>=200 or any(set(x)!=set('instrument_name obs_collection target_name n nights span ra dec'.split())for x in rows):raise ValueError('schema')
            write(f,rows);d['projected']=dig(f)
            for x in rows:print(x['instrument_name'],x['target_name'],x['n'],x['nights'])
        else:print(r.status_code)
    except requests.RequestException as e:d.update(error=type(e).__name__);print(d['error'])
    jwrite(m,d)
if __name__=='__main__':retry()
