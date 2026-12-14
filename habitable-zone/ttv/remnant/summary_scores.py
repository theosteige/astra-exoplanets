"""Tabulate the signed scores only. Never open raw time series, filter maps or pixels."""
import json,csv,collections
from pathlib import Path
D=Path(__file__).resolve().parent
def load(p):return json.loads((D/p).read_text())
def summarize():
 j=load('tests/results.json')
 assert j['lock']=='27ec53e01f93f206ea5a5705b91df3aeac77d0e2d55241c54af2e0c9873ff62d'
 f=j['replication'];records=f['science'];assert len(records)==160
 print('Retrieved',sum(len(v['hashes'])for v in j['metadata'].values()),'of 19. Active',f['active'],'of 160.')
 for k,v in f['controls'].items():
  anchor=v['control']
  print(k,v['known']['label'],anchor['events'],round(anchor.get('nominal',0.),3),round(anchor.get('sap_z',0.),3),v['required'],v['pass_control'])
 rows=[]
 for r,m in zip(records,load('trial_index.json')):
  assert r['key']==m['key']and not r['discovery_pass']
  chosen='dimming' if r['sign']==1 else 'brightening'
  branch=r['predictive'];terms=[]
  for t in ['nominal','stress']:
   terms.append(branch[t]['pdc'][chosen]if branch else None)
  item=dict(key=r['key'],P=m['clock']['P'],first=int(m['initial_failures'][0].startswith('stress.')),sign=r['sign'],n=r['n'],q=r['quarters'],z=r['z'],sap=r['sap_z'],expanded=r['strict_z'],share=r['dominance'],p=r['phase']['quarter']['p'],local=r['phase']['local']['p'],zforecast=branch['nominal']['pdc']['projected_z'][2] if branch else None,lpd=terms[0],stress=terms[1],status=r['status'],excess=r['excess'])
  rows.append(item)
  if item['first'] or r['excess']:
   print(item['key'],*[round(float(x),4) if x!=None else '-'for x in [item[q]for q in ['n','q','z','sap','expanded','p','local','zforecast','lpd','stress']]],r['status'])
 print('Statuses',collections.Counter(r['status']for r in rows))
 print('Maxima',[(a,x['both']['maximum'],x['both']['tail'])for a,x in f['null'].items()])
 with (D/'outcomes.csv').open('w')as db:
  w=csv.DictWriter(db,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':summarize()
