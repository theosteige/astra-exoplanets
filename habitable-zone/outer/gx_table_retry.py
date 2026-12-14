"""Retry only failed VizieR catalogue-description request with longer connection timeout."""
from gx_cds import *
def try_again():
    safe();prior=F/'table_list.json';old=json.loads(prior.read_bytes())
    dst=F/'table_retry.json'
    if dst.exists()or old.get('error')!='ConnectTimeout':raise ValueError('retry limited')
    url=old['url'];fields=['table_name','description']
    if not url.startswith('https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?'):raise ValueError('source')
    info=dict(utc=now(),url=url,initial=dig(prior))
    try:r=requests.get(url,timeout=(30,100),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
    except requests.RequestException as e:
        info.update(error=type(e).__name__);jwrite(dst,info);print('retry',info['error'],flush=True);return
    info.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content))
    if r.status_code==200 and not r.content.lstrip().startswith(b'<'):
        a=list(csv.DictReader(io.StringIO(r.content.decode('utf-8-sig'))))
        if a:
            if any(set(t)!=set(fields)for t in a):raise ValueError('only catalogue descriptions allowed')
            out=F/'table_retry.csv.gz';write(out,a);info.update(output=dig(out),n=len(a))
    jwrite(dst,info);print('status',r.status_code,info.get('n'))
if __name__=='__main__':try_again()
