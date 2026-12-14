"""Check pre-registered detector forecasts against the exact earlier discovery receipts only."""
from freeze import *
import statistics
def run():
 ledger=json.loads(gzip.decompress((D/'ledger.json.gz').read_bytes()))
 p={(v['KIC'],int(v['orientation'])):v for v in read(D/'placement.csv')}
 roles={(r['KIC'],int(r['quarter'])):r for r in read(D/'roles.csv.gz')}
 out=[]
 for h in read(D/'roster.csv'):
  if not int(h['science']):continue
  k=h['KIC'];f=load(D/'derived'/f'{k}.json')
  assert set(map(int,h['train'].split()))==set(v['q']for v in f['sources'])
  vals=[]
  for v in f['sources']:
   q=v['q'];entry=roles[k,q];assert entry['role']=='train'and v['sha256']==entry['seen_sha']
   e=p[k,(v['SEASON']+1)%4]
   match=int(e['module'])==v['MODULE']and int(e['output'])==v['OUTPUT']
   row=dict(KIC=k,quarter=q,season=v['SEASON'],module=v['MODULE'],output=v['OUTPUT'],pred_module=e['module'],pred_output=e['output'],matching=match,crowd=v['CROWDSAP'],frac=v['FLFRCSAP'],model_Rscale=float(h['Rscale']),sap_Rscale=1./v['CROWDSAP']**.5)
   out.append(row);vals.append(row)
  print(k,'placements',sum(t['matching']for t in vals),'of',len(vals),'crowd',*[round(fn(t['crowd']for t in vals),4)for fn in (min,statistics.median,max)],'fraction',round(min(t['frac']for t in vals),4),'model scale',round(float(h['Rscale']),4))
 with (D/'discovery_geometry.csv').open('w')as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
if __name__=='__main__':run()
