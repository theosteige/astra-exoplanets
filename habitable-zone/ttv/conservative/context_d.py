"""Descriptive D-only checks on already selected clocks. No reselection or fitted weights."""
from evidence import *
from freeze import digest
import gzip,hashlib,json
from itertools import combinations
D=Path(__file__).resolve().parent
gz=lambda n:json.loads(gzip.decompress((D/(n+'.json.gz')).read_bytes()))
def main(root):
 v=load(D/'forecast/predictions.json')
 diag={r['key']:r for r in gz('diagnostic')['results']if r['review']}
 ledger=gz('evidence_detail');freq=gz('frequency_audit')['results']
 alerts=rows(D/'period_links.csv')
 sel={z['key']:z['clock']for z in v['clocks']if z['key']in diag}
 assert sel.keys()==diag.keys()
 cache={}
 rec=dict(scope='Exploratory D-only post-selection descriptors on all survivor signs. Already frozen decisions unchanged. Clock overlap evaluated using 3.2-duration half-widths for local detrending as well as central transit widths. Rotation and registration-deviation controls do not alter signed predictions. Gaia period concentration is descriptive, with no EB exclusion or probability attached.',script=digest(D/'context_d.py'),forecast_digest=digest(D/'forecast/predictions.json'),source={},output={})
 for k,pr in sel.items():
  K=int(k.split('_')[0]);sid=str(K)
  if K not in cache:
   cache[K]=prepare(K,D/'derived')
   rec['source'][sid]=digest(D/'derived'/f'{sid}.json')
  data=cache[K]
  drop={q['n']for q in diag[k]['comparison']if q['flag']}
  a=[s for s in ledger[k]['events']if s['n']not in drop];q=measure(a)
  assert q['nominal']==diag[k]['after']['nominal']
  pairs={}
  for other,second in sel.items():
   if k==other or other.split('_')[0]!=sid:continue
   t=np.asarray([float(times(second,i))for i in range(-99,100)])
   dif=np.asarray([np.min(abs(b['t']-t))for b in a])/(pr['d']+second['d'])
   pairs[other]=dict(overlap=sum(int(u<=.5)for u in dif),within_baseline=sum(int(u<=3.2)for u in dif),window_removed=measure([b for b,u in zip(a,dif)if u>3.2]),events=[(b['q'],b['n'],float(u))for b,u in zip(a,dif)if u<=3.2])
  turns={}
  for factor in [0.,-1.,.5,1.5]:
   alt=dict(pr,A=pr['A']*factor,B=pr['B']*factor)
   turns[str(factor)]=measure([s for s in observations(data,alt)if s['n']not in drop])
  seasons={str(i):measure([b for b in a if (b['q']+2)%4!=i])for i in range(4)}
  cross=[]
  for b in alerts:
   if b['KIC']!=sid or not b['period']:continue
   T=float(b['period'])
   if not np.isfinite(T)or T<=0.:continue
   phase=np.asarray([u['t']/T%1 for u in a])
   cross.append(dict(source=b,mean_direction=[float(abs(np.mean(np.exp(2j*np.pi*w*phase))))for w in (1.,2.)],ratio=float(pr['P']/T)))
  mentions=[z for z in freq[k]if z.get('separation_arcsec',1.e6)<400. or 'separation_arcsec' not in z]
  z=dict(after_veto=q,calendar_overlap=pairs,remove_season=seasons,timing_scale=turns,identified_periods=cross,catalog_near_or_missing=mentions,shorter=diag[k]['shorter'],secondary=diag[k]['secondary'],rotation=diag[k]['spin'],cadences=pr['P']/LC)
  rec['output'][k]=z
 return rec
if __name__=='__main__':print(json.dumps(main(D),allow_nan=False,indent=1))
