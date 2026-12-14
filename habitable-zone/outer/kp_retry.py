"""Retry an already registered calibration-only public product listing using PyKOA URL formatting."""
from kp_times import *
META='7eddc0a2e353d5b9823b821d539433eb56f2b1c2342318a6c8f26829ae07a9fd'
def recover(j=0):
    r=authorized(META)[0];assert r['role']=='calibration'
    f=P/'dates/k00.csv.gz';assert dig(f)==json.loads((P/'dates/k00.json').read_bytes())['extracted']
    x=listings(r,read(f))[j]
    old=json.loads((P/f'dates/k00_products_{j}.json').read_bytes());assert old['koaid']==x['koaid']and old['error']=='ConnectionError'
    url=LIST+'?instrument=KPF&koaid='+x['koaid']+'&filehand='+x['filehand']
    out=P/f'dates/k00_retry_{j}.json'
    if out.is_file():raise FileExistsError
    info=dict(utc=now(),koaid=x['koaid'],metadata=META,url=url)
    try:
        with requests.get(url,stream=True,allow_redirects=False,timeout=(8,30))as resp:
            info.update(status=resp.status_code,ctype=resp.headers.get('Content-Type',''))
            if resp.status_code==200 and 'fits'not in info['ctype'].lower():
                b=resp.raw.read(262144,decode_content=True)
                info.update(nbytes=len(b),sha=sha(b))
                if b.strip().startswith(b'{'):
                    v=json.loads(b);info.update(keys=sorted(v.keys()),result=sorted(v.get('result',{})),products=sorted(set(re.findall(r'\bKP\.[a-zA-Z0-9_.-]+_L[12]\.fits(?:\.gz)?\b',b.decode()))))
                else:info.update(kind='non-json')
    except requests.RequestException as e:
        info.update(failure=type(e).__name__,cause=[type(z).__name__ for z in e.args])
        print(type(e).__name__,str(e)[:165])
    jwrite(out,info);print({k:info[k]for k in ['status','ctype','nbytes','keys','result','products','failure']if k in info})
if __name__=='__main__':recover()
