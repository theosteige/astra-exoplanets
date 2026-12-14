"""Collect prior planetary clocks and Gaia periods on the surrounding fields, without time-series access."""
from identity import *
def records():
 q=read(D/'masks.csv');s=read(D/'ps.csv')
 nea=read(K/'ps.csv.gz');kepler7=next(z for z in nea if z['pl_name']=='Kepler-7 b')
 assert kepler7['gaia_dr3_id'].endswith('2102117871259036672')
 data=json.loads((D/'near_archive.json').read_bytes())['identified']
 tt=read(D/'tce.csv');other=[]
 for v in data:
  sc=str(v['source_id']);k=v['host']
  row=next(j for j in read(D/'field.csv')if j['host']==k and j['GaiaDR3']==sc)
  assert row['science']=='0'
  if v['kind']=='known_system':
   assert v['known_system']=='Kepler-7'and k=='5780930';period=float(kepler7['pl_orbper'])
  elif v['kind']=='frequency':period=1./float(v['frequency'])
  else:period=float(v.get('period')or v['transit_period'])
  other.append(dict(KIC=k,GaiaDR3=sc,peer=row['KIC'],kind=v['kind'],P=period,G=row['G'],separation=row['sep_min']))
 report={}
 for v in read(D/'identities.csv'):
  k=v['KIC']
  priors=set([float(t['period'])for t in q if t['kepid']==k]+[float(t['pl_orbper'])for t in s if t['KIC']==k]+[float(t['tce_period'])for t in tt if t['kepid']==k])
  priors.update(float(t['koi_period'])for t in read(D/'kois.csv')if t['kepid']==k)
  report[k]=dict(ordinary_catalog=sorted(priors),prior_modes=sorted(z['P']for z in other if z['KIC']==k))
 save(D/'public_periods.json',report);write(D/'other_clock.csv',other)
if __name__=='__main__':records()
