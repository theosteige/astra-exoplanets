"""Run header-only analysis *after* remote mask release. Never uses GET without Range."""
from freeze_headers import D,rows,save,load,verify
import header_reader as masks
from concurrent.futures import ThreadPoolExecutor
import threading,sys,re,shutil
local=threading.local()
def gate():
 h=verify();v=load(D/'mask_release.json')
 assert v['sha256']==h and re.fullmatch('[a-f0-9]{40}',v['commit'])and v['kind']=='headers_only'
 assert v['verified_utc']>load(D/'mask_lock.json')['utc']
 return h
def read_one(row):
 import requests
 assert __debug__ and shutil.disk_usage(D).free>12*2**30
 p=D/'ranges'/f"{row['KIC']}_{int(row['q']):02d}.json"
 if not p.exists():
  if not hasattr(local,'http'):local.http=requests.Session()
  for i in range(3):
   try:
    start=masks.stamp()
    z=masks.inspect(row,local.http)
    save(p,dict(utc=start,end=masks.stamp(),row=row,attempt=i+1,**z))
    break
   except (requests.exceptions.Timeout,requests.exceptions.ConnectionError)as e:
    print('network',row['KIC'],row['q'],i+1,type(e).__name__,flush=True)
    if i==2:raise
 v=load(p);assert row==v['row']
 masks.verify(row,v['headers'],v['blocks'])
 return len(v['blocks'])
def main():
 assert __debug__ and sys.argv[1:]in (['preflight'],['rest'])
 print(gate(),flush=True);z=rows(D/'headers.csv')
 (D/'ranges').mkdir(exist_ok=True)
 for r in z[:2]:print('preflight',r['KIC'],r['q'],read_one(r),flush=True)
 if sys.argv[1:]==['preflight']:return
 with ThreadPoolExecutor(max_workers=2)as ex:
  # Keep at most two requests active and stop launching if a check fails.
  for i in range(2,len(z),2):
   sizes=list(ex.map(read_one,z[i:i+2]))
   print(i+2,z[i]['pair'],z[i]['q'],sizes,masks.stamp(),flush=True)
if __name__=='__main__':main()
