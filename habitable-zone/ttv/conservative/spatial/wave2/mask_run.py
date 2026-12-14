"""Strict single-worker header-only acquisition, after a separate verified release."""
from freeze_headers import D,rows,save,load,verify
import header_reader as masks
import time,sys,re,shutil,json
def gate():
 h=verify();v=load(D/'mask_release.json')
 assert v['sha256']==h and re.fullmatch('[a-f0-9]{40}',v['commit'])and v['kind']=='headers_only'
 assert v['verified_utc']>load(D/'mask_lock.json')['utc']
 return h
class Paced:
 def __init__(self):
  import requests
  self.s=requests.Session()
  self.next=time.monotonic()+1.2
 def record(self,event):
  with (D/'requests.jsonl').open('a')as f:print(json.dumps(event,separators=(',',':')),file=f,flush=True)
 def get(self,url,**kw):
  assert __debug__ and shutil.disk_usage(D).free>10.5*2**30
  assert url.startswith(masks.BASE)and kw['stream'] and not kw['allow_redirects']
  while time.monotonic()<self.next:time.sleep(max(0.,self.next-time.monotonic()))
  t=time.monotonic_ns()
  u=dict(utc=masks.stamp(),monotonic_ns=t,key=url[len(masks.BASE):],bounds=kw['headers']['Range'])
  self.next=time.monotonic()+1.13
  try:r=self.s.get(url,**kw)
  except Exception as ex:
   self.record(dict(**u,error=type(ex).__name__));self.next=time.monotonic()+45;raise
  self.record(dict(**u,status=r.status_code))
  if r.status_code!=206:
   r.close()
   gap=r.headers.get('Retry-After','')
   time.sleep(max(65.,float(gap) if gap.isdigit() else 0.))
   raise ValueError('non-206. Cooldown applied. Do not retry automatically.')
  return r
def read_one(row,s):
 import requests
 p=D/'ranges'/f"{row['KIC']}_{int(row['q']):02d}.json"
 if not p.exists():
  for i in range(3):
   try:
    start=masks.stamp();z=masks.inspect(row,s)
    save(p,dict(utc=start,end=masks.stamp(),row=row,attempt=i+1,**z));break
   except (requests.exceptions.Timeout,requests.exceptions.ConnectionError)as e:
    print('network',row['KIC'],row['q'],i+1,type(e).__name__,flush=True)
    s.next=time.monotonic()+45*(i+1)
    if i==2:raise
 v=load(p);assert row==v['row']
 masks.verify(row,v['headers'],v['blocks'])
 return len(v['blocks'])
def main():
 assert __debug__ and sys.argv[1:]in (['preflight'],['rest'])
 print(gate(),flush=True);z=rows(D/'headers.csv');s=Paced()
 (D/'ranges').mkdir(exist_ok=True)
 for i,r in enumerate(z):
  if i==2 and sys.argv[1:]==['preflight']:break
  print(i+1,r['pair'],r['KIC'],r['q'],read_one(r,s),masks.stamp(),flush=True)
if __name__=='__main__':main()
