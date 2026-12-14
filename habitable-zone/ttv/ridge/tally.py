"""Deterministically summarize the 200 surveys and the one prospective batch."""
from freeze_test import *
from inspect_ranks import summarize,tidy
def inject_counts():
 out=[]
 for p in sorted((D/'injected').glob('*.json')):
  q=read(p);assert len(q)==4
  for a in q:
   out.append({k:a[k]for k in ['rank','tic','g','radius','sign','period','epoch','hours','impact','depth','nominal']}|dict(nobs=a['forced']['n'],z=a['forced']['z'],ranked=' '.join(map(str,a['index']))))
 assert len(out)==96
 t=sorted(table(D/'roster.csv'),key=lambda z:-min(float(z['sn16']),float(z['snTest16'])))
 priorit={int(z['rank'])for z in t[:4]}
 for v in out:v['set']='top4'if v['rank']in priorit else'hash20'
 p=D/'injection_table.csv'
 data=sorted(out,key=lambda x:(x['rank'],x['radius'],-x['sign']))
 import io
 f=io.StringIO();w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
 if p.exists():assert p.read_bytes()==f.getvalue().encode()
 else:p.write_bytes(f.getvalue().encode())
 totals=[]
 for tag in ['top4','hash20']:
  for rad in [1.6,2.4]:
   for sg in [1,-1]:
    z=[v for v in out if v['set']==tag and v['radius']==rad and v['sign']==sg]
    totals.append(dict(group=tag,radius=rad,sign=sg,n=len(z),covered=sum(v['nobs']>=3 for v in z),matching=sum(bool(v['ranked']) for v in z),first=sum('1'in v['ranked'].split()for v in z)))
 return totals
def surveys():
 a,b=summarize();rob=decoded(D/'robust.json.gz')
 scores=[]
 for sg in [1,-1]:
  x=tidy(b,sg);c=[r for r in rob if r['sg']==sg]
  scores.append(dict(sign=sg,possible_hosts=len(tidy(b,sg,False)),screened=len(x),rocky=sum(r['rp']<=1.6 for r in x),clocks=len(c),robust_metric_gt_5=sum(r['merit']>5. for r in c),robust_metric_gt_5_5=sum(r['merit']>5.5 for r in c)))
 return dict(n=len(a),fits=len(b),cadences=sum(v['npts']for v in a),exposure_days=sum(v['days']for v in a),score=scores)
def outcome():
 data=read(D/'reserve/outcomes.json');assert len(data)==5
 final=[];attempted=0;accepted=0;network=0
 st=read(T/'lock.json')['stars']
 for k,u in zip(data,st):
  for v in u['visits']:
   r=read(D/'reserve'/k['tic']/(v['sec']+'.json'))
   assert r['visit']==v
   attempted+=1;accepted+=r['success'];network+=sum(a.get('nbytes',0)for a in r['attempts'])
  for a,m in zip(k['results'],u['families']):
   main=a['main'];sec=a['second'];assert m['sign']==a['sign']and m['index']==a['index']
   final.append(dict(tic=k['tic'],period=m['models'][0][0],sign=m['sign'],nvisits=k['nvalid'],missing=k['missing'],status='insufficient'if 'invalid'in main else'passed'if m['index']in k['pass_indices']else'control'if m['sign']<0 else'failed',photometry=a['pass_gate'],aperture=sec.get('z'),**{key:main.get(key)for key in ('events','sectors','score','anchor','posterior_average','ppm','error','loo','single_event_drop','one_tail','n_null','invalid')}))
 assert len(final)==11 and attempted==69
 return dict(attempted=attempted,accepted=accepted,payload_bytes=network,records=final)
def record_all():
 verify_test();r=dict(discovery=surveys(),injection=inject_counts(),reserve=outcome())
 p=D/'results.json'
 if p.exists():assert read(p)==r
 else:write(p,r)
 print(r['discovery'])
 print('Held-out status',r['reserve']['accepted'],r['reserve']['payload_bytes'])
 for v in r['reserve']['records']:
  print(v['tic'],v['sign'],round(v['period'],6),v['status'],v['events'],*[round(v[z],4)if v[z]!=None else None for z in ['anchor','score','one_tail','aperture']])
if __name__=='__main__':record_all()
