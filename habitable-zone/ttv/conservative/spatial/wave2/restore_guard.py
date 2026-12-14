"""Only annotate already logged incomplete HTTP ranges, with no network or FITS access."""
from guard import *
import collections,shutil
def record():
 assert shutil.disk_usage('.').free>9.3*2**30
 h=check();rec=load(D/'storage_release.json')
 assert rec['sha256']==h
 target=D/'stops.json'
 obj=load(target)if target.exists()else dict(prefixes=[],interruptions=[])
 rows0=[json.loads(v)for v in (D/'requests.jsonl').read_text().splitlines()]
 assert all(v['status']==206 and v['utc']>rec['verified_utc']for v in rows0)
 q=rows0[-1];item=next(u for u in rows(D/'headers.csv')if u['key']==q['key'])
 n=item['KIC']+'_'+item['q'].zfill(2)+'.json'
 assert not (D/'ranges'/n).exists()
 group=[u for u in rows0 if u['key']==q['key']]
 segments=[]
 for u in group:
  if u['bounds']=='bytes=0-2879':segments.append([])
  segments[-1].append(u)
 assert all(1<=len(z)<=9 for z in segments)
 obj['prefixes']=[s for s in obj['prefixes']if s['key']!=q['key']]+[dict(key=q['key'],rows=group,segments=segments)]
 obj['interruptions'].append(dict(last=q['utc'],recorded=datetime.datetime.now(datetime.timezone.utc).isoformat(),reason='9.3 GiB disk floor',key=q['key'],blocks=len(segments[-1])))
 if target.exists():assert obj['interruptions'][-1]['last']!=obj['interruptions'][-2]['last']
 target.write_text(json.dumps(obj,indent=1)+'\n')
 print(q['key'],len(segments[-1]))
if __name__=='__main__':record()
