"""Target-level public record checks. Record provenance and exact matching sections.
Metadata only. No target-file downloads or external photometry are opened.
"""
from pathlib import Path
import datetime,json,hashlib,sys,requests,time,csv,os,re
root=Path('prior_art')
def digest(b):return hashlib.sha256(b).hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def get(url,dest):
 if dest.is_file():
  b=dest.read_bytes()
  assert digest(b)==json.loads(dest.with_suffix(dest.suffix+'.origin').read_bytes())['sha256']
  return b
 r=requests.get(url,headers={'User-Agent':'CoolHostSurvey/1.0 (astronomy research)'},timeout=(10,50))
 r.raise_for_status();b=r.content
 if dest.suffix=='.json':json.loads(b)
 dest.parent.mkdir(exist_ok=True,parents=True);dest.write_bytes(b)
 dest.with_suffix(dest.suffix+'.origin').write_text(json.dumps(dict(url=url,utc=utc(),sha256=digest(b),bytes=len(b)),indent=2))
 return b
def linked(tic,host,path):
 q=Path(path)
 if not q.is_file():return []
 names=q.read_text().splitlines();url=names[0];user,repo=url.split('/')[4:6];commit=url.split('/')[-1]
 toc=re.search('TOI[- ]?(\\d+)',host,re.I)
 hrefs=[]
 for key in names[1:]:
  if not (re.search(r'(?<![0-9])'+str(tic)+r'(?![0-9])',key) or (toc and re.search(r'toi[-_]?'+toc[1]+r'(?![0-9])',key))):continue
  if not re.fullmatch(r'[a-zA-Z0-9_./-]+',key) or '..'in key:continue
  if not (key.endswith('.json')or key.endswith('.md')):continue
  href='https://raw.githubusercontent.com/'+user+'/'+repo+'/'+commit+'/'+key
  filename=root/str(tic)/(repo+'-'+Path(key).name)
  b=get(href,filename)
  hrefs.append(dict(url=href,sha256=digest(b),file=str(filename)))
 return hrefs
def check(tic,host):
 d=root/str(tic);d.mkdir(exist_ok=True,parents=True)
 u=f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json'
 b=get(u,d/'exofop.json')
 a=json.loads(b)
 assert 'basic_info' in a
 info=a['basic_info']
 per=[];filelist=[];tags=[]
 for row in a.get('planet_parameters',[]):
  if 'prov'in row:continue
  per.append({k:row.get(k) for k in ['toi','name','per','per_e','epoch','pdate','ptag','pnotes'] if row.get(k)})
 for row in a.get('files',[]):
  filelist.append({k:row.get(k)for k in ['fid','fname','fplname','ftag','fdesc','ftoi','fdate']if row.get(k)})
 for k,v in a.items():
  if isinstance(v,list) and v:
   for rec in v:
    if not isinstance(rec,dict):continue
    for key,val in rec.items():
     if re.search(r'tag|note|comment',key,re.I) and val:tags.append(str(val))
 linkedfiles=[]
 for f in ['exo_tree.txt','sky_tree.txt']:
  linkedfiles+=linked(tic,host,Path('../refs')/f)
 out=dict(tic=tic,host=host,exofop=u,sha256=digest(b),names=info.get('star_names'),sections={k:len(v)for k,v in a.items() if isinstance(v,list)},planet_parameters=per,uploaded_files=filelist,tags=sorted(set(tags)),reports=linkedfiles)
 (d/'metadata.json').write_text(json.dumps(out,indent=1))
 print(tic,host,'n_model',len(per),'n_file',len(filelist),'n_tags',len(set(tags)),'n_github',len(linkedfiles),'periods',sorted(set(str(x.get('per','')) for x in per))[:15],flush=True)
def main():
 stars={int(r['tic']):r['name']for r in csv.DictReader(open('target_list.csv'))}
 for key in sys.argv[1:]:
  t=int(key)
  try:check(t,stars[t])
  except Exception as e:print('ERROR',t,str(e)[:200],flush=True)
  time.sleep(.25)
if __name__=='__main__':main()
