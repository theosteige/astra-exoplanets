"""Guarded one-shot retrieval or local replay of the precisely listed verification rows."""
from scoring import *
import argparse,datetime,re,time
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save_new(p,v):
 with Path(p).open('x')as f:json.dump(v,f,indent=1,allow_nan=False);f.write('\n')
def verify():
 assert __debug__, 'do not disable assertions'
 assert digest(HERE/'lock.json')==(HERE/'lock.sha256').read_text().split()[0]
 lock=load(HERE/'lock.json')
 for p,h in lock['sealed'].items():assert digest(HERE/p)==h,p
 return lock
def raw_paths(ko,where):
 name=ko.replace('.','_');return where/(name+'.tsv'),where/(name+'.meta.json')
def query(ko):
 return {'-source':'J/ApJS/225/9/table3','-out':'KOI,N,tn,O-C,e_O-C,f_O-C,Out,Over','-out.max':'unlimited','KOI':ko,'N':','.join(str(n)for k,n in ID if k==ko),'tn':'1115..1522'}
def get_one(ko,where,release):
 import requests
 p,m=raw_paths(ko,where);assert not p.exists()and not m.exists()
 url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
 for attempt in range(3):
  start=now()
  try:
   r=requests.get(url,params=query(ko),timeout=(7,40),headers={'User-Agent':'PublicSurveyResearch/1.0 Chronological timing test'});r.raise_for_status();b=r.content
   break
  except requests.RequestException:
   if attempt==2:raise
   time.sleep(2.)
 receipt=dict(koi=ko,requested=start,received=now(),remote=release,lock=digest(HERE/'lock.json'),url=r.url,size=len(b),sha256=hashlib.sha256(b).hexdigest())
 try:read_rows(b.decode(),ko)
 except Exception:
  save_new(where/'quarantined.json',receipt);raise RuntimeError('Unusable response. No further tests permitted.')
 with p.open('xb')as f:f.write(b)
 save_new(m,receipt)
def local(where):
 verify()
 assert not(where/'quarantined.json').exists()
 v=[];h={}
 for ko in ['1422.05','1422.04']:
  p,m=raw_paths(ko,where);receipt=load(m)
  assert receipt['lock']==digest(HERE/'lock.json')and receipt['sha256']==digest(p)
  assert receipt['koi']==ko
  v.extend(read_rows(p.read_text(),ko));h[p.name]=digest(p)
 return dict(lock=digest(HERE/'lock.json'),archive=h,measurements=v,results=score(v))
def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('mode',choices=['online','replay','check'])
 ap.add_argument('--release',help='independently verified pre-test commit SHA after explicit clearance')
 ap.add_argument('--data',type=Path,default=HERE.parent/'test296')
 a=ap.parse_args();lock=verify();where=a.data
 if a.mode=='check':
  for ko in ['1422.05','1422.04']:print(query(ko))
  print('Offline prediction verified',digest(HERE/'lock.json'));return
 if a.mode=='online':
  if not re.fullmatch('[0-9a-f]{40}',a.release or ''):raise ValueError('Explicit clearance and remote commit required')
  where.mkdir(exist_ok=False)
  save_new(where/'started.json',dict(release=a.release,utc=now(),lock=digest(HERE/'lock.json')))
  for ko in ['1422.05','1422.04']:get_one(ko,where,a.release)
  pred=local(where);save_new(where/'result.json',pred)
 else:
  pred=local(where)
  if (where/'result.json').exists():
   old=load(where/'result.json')
   assert old['archive']==pred['archive']and old['results']['status']==pred['results']['status']
   if 'gain'in pred['results']['primary']:assert abs(old['results']['primary']['gain']-pred['results']['primary']['gain'])<1e-6
 print(json.dumps(pred['results'],indent=1))
if __name__=='__main__':main()
