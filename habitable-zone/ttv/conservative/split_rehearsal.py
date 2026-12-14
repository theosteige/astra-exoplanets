"""Separated paired injections, one clock per star. All registered clocks still compete."""
from rehearsal import *
def run_separated(root,dest,n=12):
 p=model_input(root)[0];cnt=collections.Counter();ix={}
 for r in p['clocks']:
  k=r['KIC'];ix[r['id']]=cnt[k];cnt[k]+=1
 assert len(cnt)>=3 and max(cnt.values())>=1
 logs=[];table=[]
 for i in range(n):
  for mode in (1.,-1.):
   for col in range(max(cnt.values())):
    v=extract(root,i,mode,False,col)
    v['strip']=col
    v['injected']=[j for j,r in enumerate(p['clocks'])if col%cnt[r['KIC']]==ix[j]]
    assert len(v['injected'])==len(cnt)
    logs.append(v)
  print(i,flush=True)
 with (dest/'separated.json.gz').open('xb')as f:f.write(gzip.compress(json.dumps(logs,separators=(',',':'),allow_nan=False).encode(),mtime=0))
 for x in p['clocks']:
  i=x['id'];col=ix[i];modes=[]
  for mode in (1.,-1.):
   sub=[r['cases'][i]for r in logs if r['mode']==mode and r['strip']==col and i in r['injected']]
   assert len(sub)==n
   modes.append(dict(amplitude=mode,n=n,active=sum(z['active']for z in sub),passed=sum(not z['fail']for z in sub),signed_z=np.quantile([z['z']for z in sub],[.1,.5,.9]).tolist(),high_negative=sum(z['negative']for z in sub)))
  table.append(dict(key=x['key'],index=i,strip=col,sensitivity=modes))
 save(dest/'separated_summary.json',dict(note='One D-conditional injection per star, 12 independent synthetic noise assignments, headline results taken from the first strip injecting each clock. Every original clock is still scored in the family.',trials=table))
if __name__=='__main__':run_separated(BASE,BASE/'forecast')
