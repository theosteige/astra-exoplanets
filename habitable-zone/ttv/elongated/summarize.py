"""Audit discoveries and tests separately. No network access or tuning."""
from test_lock import verify_test,audit,WHITELIST
from freeze import D,digest,load,read,save
import json,csv,gzip
def discovery():
 h,cases=verify_test();r,t,v=audit()
 p=load(D/'injection_plan.json');calib=load(D/'calibration_test.json')
 ctrl=[]
 for q in sorted((D/'cal_scan').glob('*.json')):
  a=load(q);k=a['KIC'];m=calib['controls'][str(k)]
  ctrl.append(dict(KIC=k,name=a["name"],rank_dim=a['rank_dip'],rank_bright=a['rank_bright'],score=m['primary'].get('z'),n=m['primary']['n'],retrospective=m['status']))
 inj={}
 for x in p['plans']:
  d=inj.setdefault(str(x['Rp']),dict(pairs=0,dim=0,bright=0))
  q=load(D/f"injected/{x['KIC']}.json")
  assert q['plan']==digest(D/'injection_plan.json')
  res=q['results'];assert [a['sign']for a in res]==[1,-1]
  d['pairs']+=1;d['dim']+=int(res[0]['hit']is not None);d['bright']+=int(res[1]['hit']is not None)
 e=read(D/'evidence.csv.gz')
 assert len({v['KIC']for v in e})==98
 count={str(s):len({v['KIC']for v in e if int(v['sign'])==s and v['in_zone']=='True' and float(v['rank'])>=6.5})for s in [1,-1]}
 c=read(D/'challenge.csv')
 def levels(sign):
  a=[w for w in c if sign*int(w['label'])>0]
  return [len(a),sum(v['gate']=='True'for v in a),sum(t['eligible']and t['sign']==sign for b in cases.values()for t in b)]
 src=[s for a in r.values()for s in a['sources']]
 return dict(lock=h,stars=len(r),discovery_files=len(t),reserve_files=len(v),discovery_raw=sum(x['bytes']for x in src),discovery_selected=sum(x['selected']for x in src),controls=ctrl,injection=inj,refits=len(e),n_star_in_band_rank_ge65=count,filters={s:levels(j)for s,j in [('dip',1),('bright',-1)]})
def report():
 s=discovery();h,cases=verify_test();m=load(D/'tests/results.json');assert m['lock']==h==s['lock']
 openq=[];out=[]
 for k,(choices,quarters)in WHITELIST.items():
  a=m['outcomes'][str(k)];assert a['choices']==choices
  for q in quarters:openq.append(load(D/f'tests/{k}/q{q:02d}.json'))
  for j,obj in zip(choices,cases[str(k)]):
   r=a['tests'][str(j)];z=r['primary'];p=obj['prediction']
   vals={key:z.get(key)for key in ['z','n','quarters','covered','depth','error','p_phase','p_bright','phase_draws','secondary_z','oddeven','positive']}
   out.append(dict(KIC=k,choice=j,label=obj['label'],reference=obj['skip'],quarters_used=obj['use'],period=p.get('interleaved_period',p['nominal'][0]),clock_period=p['nominal'][0],mean_period=p['mean'][0],forecast_ppm=p['mean'][3],forecast_error_ppm=p['sd'][3],status=r['status'],**vals,sap_z=r['sap'].get('z'),point_z=r['point'].get('z'),corrected=r.get('corrected_tail'),gates_failed=[tag for tag,ok in r.get('tests',{}).items()if not ok]))
 w=m['outcomes']['3967326']
 s.update(alias_veto=dict(flag=w['shorter_period_flag'],blocked=w['alias_blocks_advancement']))
 s.update(test_files=len(openq),remaining=s['reserve_files']-len(openq),test_raw=sum(v['expected_bytes']for v in openq if 'expected_bytes'in v),test_selected=sum(v['valid']for v in openq if 'valid'in v),test_results=out)
 return s
if __name__=='__main__':
 data=report();path=D/'summary.json'
 if path.exists():assert load(path)==data
 else:save(path,data)
 print(data['injection'],data['n_star_in_band_rank_ge65'],data['filters'],flush=True)
 for t in data['test_results']:print(t['KIC'],t['choice'],t['status'],t['z'],t['sap_z'])
