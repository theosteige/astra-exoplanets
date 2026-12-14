"""Read-only metadata, no list of individual transit times or light curves."""
from pathlib import Path
import csv,datetime,hashlib,json,gzip,io,time,re,os,sys
import requests,shutil
from urllib.parse import quote
WORK=Path(__file__).resolve().parent
P=WORK/'prior';P.mkdir(exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def digest(p):return sha(Path(p).read_bytes())
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def load(p):return json.loads(Path(p).read_text())
def save(p,obj):Path(p).write_text(json.dumps(obj,indent=1)+'\n')
def fetch(name,url,params=None,cap=20_000_000):
    p=P/name;m=p.with_name(p.name+'.meta.json')
    if m.exists()and p.exists():
        b=p.read_bytes();assert sha(b)==load(m)['sha256'];return b
    assert shutil.disk_usage(P).free>10.5*2**30
    time.sleep(1.15)
    try:
        start=utc()
        r=requests.get(url,params=params,timeout=(7,32),headers={'User-Agent':'PublicSurveyResearch/1.0 Literature verification'},allow_redirects=False,stream=True)
        if r.status_code in (429,503):
            r.close()
            time.sleep(70.)
        r.raise_for_status()
        assert r.status_code==200,r.status_code
        raw=io.BytesIO()
        for chunk in r.iter_content(65536):
            if raw.tell()+len(chunk)>cap:raise RuntimeError('size limit')
            raw.write(chunk)
        b=raw.getvalue()
        if len(b)<10:raise ValueError('empty')
        p.write_bytes(b);save(m,dict(url=r.url,requested=start,received=utc(),n=len(b),sha256=sha(b)))
        print('received',name,len(b),flush=True);return b
    except Exception as e:
        with (P/'errors.log').open('a')as fp:fp.write(utc()+' '+name+' '+repr(e)[:250]+'\n')
        print('error',name,repr(e)[:85],flush=True)
