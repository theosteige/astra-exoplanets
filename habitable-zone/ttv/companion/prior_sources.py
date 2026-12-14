"""Schedule-level receipts. No uploads or payloads beyond published catalog and file metadata."""
from design import *
from prior_review import review
def ledger():
 out={};c=review(D/'prior')
 assert c==read(D/'prior_review.json')
 for k,v in sorted(c.items()):
  p=D/'prior'/k;screen=read(p/'screen.json')
  meta={}
  for key in screen['status']:
   m=read(p/(key+'.meta.json'));assert digest(p/key)==m['sha256']
   meta[key]=m
  assert not v['zenodo']['n']and v['datacite']['n']==1 and v['datacite']['items'][0][0]=='10.5281/zenodo.24133037'
  assert not v['nasa']['toi']
  assert all(not s['fplname']and not s['ftoi']for s in screen['files'])
  masks=[float(r['period'])for r in rows(D/'masks.csv')if k==r['kepid']]
  nr=[float(s['koi_period'])for s in v['nasa']['koi']]+[float(s['pl_orbper'])for s in v['nasa']['confirmed']]
  novel=[q for q in nr if min(abs(q/x-1)for x in masks)>=.001]
  out[k]=dict(receipts=meta,screen=digest(p/'screen.json'),sentinel=screen['html'],counts=screen['counts'],uploads=screen['files'],periods=nr,new_periods=novel,prior_error=(p/'errors.log').read_text()if(p/'errors.log').is_file()else None)
  assert not novel,(k,novel)
 return out
if __name__=='__main__':
 a=ledger()
 file=D/'prior_sources.json'
 if file.is_file():assert a==read(file)
 else:file.write_text(json.dumps(a,indent=1)+'\n')
 print(len(a),'sources',sum(len(v['uploads'])for v in a.values()),'files')
