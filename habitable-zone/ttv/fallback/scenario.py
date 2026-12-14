"""Aggregate earlier static sensitivity scenarios over the sealed sample only."""
from freeze import *
import math
def run():
 assert verify()
 stars={v['KIC']:v for v in read(D/'roster.csv')if v['science']=='1'}
 q=[r for r in read(D/'forecasts.csv.gz') if r['KIC']in stars]
 assert len(q)==29*15
 out=[]
 for kind in ('linear','jitter','large_shift'):
  for limit in [1.6,2.5]:
   matches=[r for r in q if float(r['rad'])<=limit and r['name']==kind]
   out.append(dict(scenario=kind,maximum_radius=limit,**{key:sum(float(r[key])for r in matches)for key in ['gross','insufficient_seeds','below10','both','band','zone23']}))
 (D/'scenario.json').write_text(json.dumps(dict(assumptions='Illustrative expectations before real calibration. All systems fixed or all offset. Berger optimistic regions before final overlap cut. Nominal 0.26 objects per star, 0.20 at or below 1.6 Earth radii. No prior frequency for timing displacements. These values are not probabilities of discovery or validation.',results=out),indent=1)+'\n')
 for n in out:print(n['scenario'],n['maximum_radius'],*[round(n[k],5) for k in ['gross','insufficient_seeds','below10','both']])
if __name__=='__main__':run()
