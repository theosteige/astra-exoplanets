"""Auditable counts on frozen outputs. No network, data retrieval or refitting."""
from test_lock import verify_test,audit,WHITELIST
from freeze import D,digest,load,read
import json,csv,gzip
def discovery():
 h,cases=verify_test();r,t,v=audit()
 p=load(D/'injection_plan.json')
 ctrl=[]
 for q in sorted((D/'cal_scan').glob('*.json')):
  a=load(q);k=a['KIC'];j=-1 if a['name']=='Kepler-378 c' else 0;m=load(D/f'verification_calibration/{k}_{j}.json')
  assert m['control']and m['retrospective']
  ctrl.append(dict(KIC=k,name=a["name"],rank_dim=a['rank_dip'],rank_bright=a['rank_bright'],score=m['primary'].get('z'),n=m['primary']['n'],retrospective=m['status']))
 inj={}
 for x in p['plans']:
  d=inj.setdefault(str(x['Rp']),dict(pairs=0,dim=0,bright=0))
  q=load(D/f"injected/{x['KIC']}.json")
  assert q['plan']==digest(D/'injection_plan.json')
  res=q['results'];assert [a['sign']for a in res]==[1,-1]
  d['pairs']+=1;d['dim']+=int(res[0]['hit']is not None);d['bright']+=int(res[1]['hit']is not None)
 e=read(D/'evidence.csv.gz')
 assert len({v['KIC']for v in e})==len(r)==40
 count={str(s):len({v['KIC']for v in e if int(v['sign'])==s and v['in_zone']=='True' and float(v['rank'])>=6.5})for s in [1,-1]}
 activity=[dict(KIC=z['KIC'],choice=z['choice'],raw=z['raw'].get('nominal'),trim=z['trimmed'].get('nominal'))for z in load(D/'robust.json')]
 src=[s for a in r.values()for s in a['sources']]
 return dict(lock=h,stars=len(r),discovery_files=len(t),reserve_files=len(v),discovery_raw=sum(x['bytes']for x in src),discovery_selected=sum(x['selected']for x in src),controls=ctrl,injection=inj,refits=len(e),n_star_in_band_rank_ge65=count,single_point_removal=activity)
def report():
 s=discovery();h,cases=verify_test();m=load(D/'tests/results.json');assert m['lock']==h==s['lock']
 openq=[];out=[]
 for k,(choices,quarters)in WHITELIST.items():
  a=m['outcomes'][str(k)];assert a['choices']==choices
  for q in quarters:openq.append(load(D/f'tests/{k}/q{q:02d}.json'))
  for j,obj in zip(choices,cases[str(k)]):
   r=a['tests'][str(j)];z=r['primary'];p=obj['prediction']
   vals={key:z.get(key)for key in ['z','n','quarters','covered','depth','error','p_phase','p_bright','phase_draws','secondary_z','oddeven','positive']}
   out.append(dict(KIC=k,choice=j,known=(j<=0),period=p['nominal'][0],forecast_ppm=p['mean'][3],forecast_error_ppm=p['sd'][3],status=r['status'],**vals,sap_z=r['sap'].get('z'),gates_failed=[tag for tag,ok in r.get('tests',{}).items()if not ok]))
 w=m['outcomes']['9718066']['extra_aliases']
 s.update(alias_veto={f:dict(period=q['period'],n=q['primary']['n'],z=q['primary'].get('z'),sap=q['sap'].get('z'),flag=q['flag'])for f,q in w.items()})
 s.update(test_files=len(openq),remaining=s['reserve_files']-len(openq),test_raw=sum(v['expected_bytes']for v in openq),test_selected=sum(v['valid']for v in openq),test_results=out)
 return s
if __name__=='__main__':
 data=report();b=(json.dumps(data,indent=1,allow_nan=False)+'\n').encode()
 path=D/'summary.json'
 if path.exists():assert path.read_bytes()==b
 else:path.write_bytes(b)
 print(data['injection'],data['n_star_in_band_rank_ge65'],flush=True)
 for t in data['test_results']:print(t['KIC'],t['choice'],t['status'],t['z'],t['sap_z'])
