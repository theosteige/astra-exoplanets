"""Account for all ground source IDs, repeated queries, sign trials and exclusions."""
from verify_correction import *
from collections import Counter
def sign(data):
 st=table(D/'roster.csv')
 def higher(sign):
  v=[r for r in data if r['sign']==sign and float(r['rEarth'])<=2.5]
  return dict(stars=len(set(r['key']for r in v)),event_rows=len(v),best=(v[0]if v else None))
 return {v:higher(v)for v in ('dip','bright','dip_pair','bright_pair')}
def totals(base=D):
 primary=[load(p)for p in (base/'reduced').glob('*.json')];corrected=[load(p)for p in (base/'corrected').glob('*.json')]
 issues=[load(p)for k in ('reduced','corrected')for p in (base/k/'issues').glob('*.json')]
 assert len(primary)==185 and len(corrected)==73 and len(issues)==163
 direct={r['key']for r in load(base/'association/crosswalk.json')if r['aligned']}
 accepted=[v for v in primary if v['key']in direct]+corrected
 assert len(accepted)==len({v['key']for v in accepted})==182
 assert sum(v['star']['role']=='science'for v in accepted)==175
 sets=dict(direct=len(direct),repaired=len(corrected),nraw=sum(v['rows']for v in accepted),bins=sum(v['reduced']['n']for v in accepted),science_bins=sum(v['reduced']['n']for v in accepted if v['star']['role']=='science'),n_unqueried=sum(not v['requests']for v in issues),failed_queried=sum(bool(v['requests'])for v in issues),total_bytes=sum(g['bytes']for v in primary+corrected+issues for g in v['requests']if 'bytes'in g),total_raw=sum(g['rows']for v in primary+corrected+issues for g in v['requests']if 'rows'in g),min_corr=min(v['reduced']['clock']['low_sec']for v in accepted),max_corr=max(v['reduced']['clock']['high_sec']for v in accepted),max_clock_error=max(v['reduced']['clock']['max_grid_error_sec']for v in accepted))
 out=dict(accounting=sets,counts=sign(table(base/'ranking.csv')))
 injections=[load(p)for p in (base/'injections').glob('*.json')]
 assert len(injections)==40
 out['injections']={}
 for group in ('HZ','covered'):
  li=[v for v in injections if v['case']==group]
  events=Counter(v['clock']['n']for v in li)
  rows=[]
  for radius in ((1.6,2.4)if group=='HZ'else(0.,)):
   for sg in (1,-1):
    a=[z for v in li for z in v['results']if z['sign']==sg and (z['radius']==radius or group=='covered')]
    for method in ('primary','dealias'):
     rows.append(dict(n=len(a),sign=sg,radius=radius,search=method,any=int(sum(bool(j[method]['matches'])for j in a)),first=int(sum(any(y['position']==1 for y in j[method]['matches'])for j in a))))
  out['injections'][group]=dict(schedule=dict(sorted((str(k),v)for k,v in events.items())),trials=rows)
 return out
if __name__=='__main__':
 obj=totals();print(obj['accounting']);print([(k,v['stars'])for k,v in obj['counts'].items()])
 p=D/'totals.json'
 if p.exists():assert load(p)==obj
 else:p.write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n')
