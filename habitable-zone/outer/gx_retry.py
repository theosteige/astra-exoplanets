"""Retry three ESO aggregate metadata reads with the same selectors and a longer connection timeout."""
from gx_ground import *
def retry():
    safe()
    with requests.Session()as conn:
        for name in ['science_programmes','exposed_tables','facilities']:
            src=GROUND/(name+'.json');dst=GROUND/(name+'_retry.json');csvfile=GROUND/(name+'_retry.csv.gz')
            rec=json.loads(src.read_bytes())
            if 'error'not in rec or dst.exists():continue
            uri=rec['url']
            if not uri.startswith('https://archive.eso.org/tap_obs/sync?'):raise ValueError('expected ESO')
            info=dict(utc=now(),url=uri,initial=dig(src))
            try:r=conn.get(uri,timeout=(30,115),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
            except requests.RequestException as e:
                info.update(error=type(e).__name__);jwrite(dst,info);print(name,info['error'],flush=True);break
            info.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content))
            if r.status_code==200 and not r.content.lstrip().startswith(b'<'):
                data=[{k.lower():v for k,v in t.items()}for t in csv.DictReader(io.StringIO(r.content.decode('utf-8-sig')))]
                if data:write(csvfile,data);info['output']=dig(csvfile)
                info['n']=len(data)
            jwrite(dst,info);print(name,r.status_code,info.get('n'),flush=True)
            if r.status_code!=200:break
            time.sleep(2.)
if __name__=='__main__':retry()
