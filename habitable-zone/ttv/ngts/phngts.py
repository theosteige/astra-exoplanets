"""Identifier searches only, using the earlier Planet Hunters NGTS publication."""
from proposed import *
import requests,hashlib,subprocess,datetime
def get(n,u):
 p=M/(n+'.gz')
 if p.exists():return gzip.decompress(p.read_bytes())
 s=requests.get(u,timeout=(8,25),stream=True);s.raise_for_status()
 if int(s.headers.get('Content-Length','0'))>18_000_000:raise ValueError('size')
 raw=s.content
 if len(raw)>18_000_000:raise ValueError('size')
 p.write_bytes(gzip.compress(raw,mtime=0))
 p.with_suffix('.json').write_text(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),url=u,status=s.status_code,size=len(raw),sha256=hashlib.sha256(raw).hexdigest()),indent=1)+'\n')
 return raw
def main():
 try:
  b=get('phdoi','https://api.crossref.org/works/10.3847/1538-3881/ad32c8');q=json.loads(b)['message']
  print({k:q.get(k)for k in ['volume','issue','page','article-number']},flush=True)
 except Exception as e:print(str(e)[:120],flush=True)
 for i,u in enumerate(['https://iopscience.iop.org/article/10.3847/1538-3881/ad32c8/pdf','https://pureadmin.qub.ac.uk/ws/portalfiles/portal/587831636/Planet_hunters_NGTS.pdf']):
  try:
   b=get('phpaper'+str(i),u)
   if not b.startswith(b'%PDF'):continue
   a=subprocess.run(['pdftotext','-layout','-','-'],input=b,capture_output=True,check=True).stdout
   (D/'ph_text.txt').write_bytes(a)
   print('paper',len(b),len(a),flush=True)
   return
  except Exception as e:print(str(e)[:120],flush=True)
if __name__=='__main__':main()
