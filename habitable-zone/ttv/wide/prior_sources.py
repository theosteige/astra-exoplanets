"""Hash public metadata receipts, community tags and uploads. Never download attached observations."""
from design import *
from prior_review import review
import re
def run():
 c=review(D/'prior');assert c==read(D/'prior_review.json')
 out={};alias={}
 for k,v in sorted(c.items()):
  p=D/'prior'/k;screen=read(p/'screen.json');meta={}
  for key in screen['status']:
   m=read(p/(key+'.meta.json'));assert digest(p/key)==m['sha256']
   meta[key]=m
  masks=[float(r['period'])for r in rows(D/'masks.csv')if k==r['kepid']]
  masks+=[float(r['pl_orbper'])for r in rows(D/'ps.csv')if k==r['KIC']]
  nr=[float(s['koi_period'])for s in v['nasa']['koi']]+[float(s['pl_orbper'])for s in v['nasa']['confirmed']]+[float(s['pl_orbper'])for s in v['nasa']['toi']]
  novel=[q for q in nr if min(abs(q/x-1.) for x in masks)>=.001]
  assert not novel
  search='candidate|additional|period|planet|TCE|day|\\beb\\b|ephem|fold|eclip|transit|[0-9]\\.[0-9]{2,}\\s*d'
  args=[h['fname']for h in screen['files']if re.search(search,h['fname']+' '+str(h.get('fdesc')),re.I)]
  out[k]=dict(receipts=meta,screen=digest(p/'screen.json'),sentinel=screen['html'],counts=screen['counts'],uploads=screen['files'],title_hits=args,periods=nr,unaccounted=novel)
  names=screen['names'].split(', ')
  alias[k]=dict(TIC=screen['TIC'],aliases=names,extra=list(dict.fromkeys(u for u in names if u not in screen['aliases'])),dr4=next(e[9:]for e in names if e.startswith('Gaia DR4 ')))
 assert read(D/'aliases.json')==alias
 print('Sources',len(c),'files',sum(x['files']for x in c.values()),'tags',sum(len(x['tags'])for x in c.values()),'grid_tags',sum(len(x['grid_tags'])for x in c.values()))
 print([(k,a['title_hits'][:4])for k,a in out.items()if a['title_hits']])
 dest=D/'prior_sources.json'
 if dest.exists():assert read(dest)==out
 else:dest.write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
