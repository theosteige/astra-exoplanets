"""Static-only extension beyond previously active training directions. No light curves."""
from identity import *
from collections import defaultdict
W=D.parent
def info(name):return read(W/name)
def table():
 source=info('interior/all_host_metadata.csv.gz')
 assert len(source)==695
 lock=json.loads((W/'interior/allocation.json').read_bytes())
 assert digest((W/'interior/all_host_metadata.csv.gz').read_bytes())==lock['sealed']['all_host_metadata.csv.gz']
 def dists(a,b):
  x,y,u,v=map(math.radians,map(float,[a['ra'],a['dec'],b['ra'],b['dec']]))
  return math.hypot((x-u)*math.cos((y+v)/2.),y-v)*206264.806
 new=sum([info(t)for t in ['interior/metadata.csv','companion/identity.csv']],[])
 guard=json.loads((W/'companion/history.json').read_bytes())['blocked']
 spent={int(v['KIC'])for v in new}|set(map(int,guard))
 tags=info('interior/static/furlan2.tsv')
 image={v['KIC']:v for v in tags}
 stars=[]
 for t in source:
  if int(t['KIC'])in spent or t['excluded']!='False':continue
  if float(t['blocked'])<=180. or min(dists(t,z)for z in new)<180.:continue
  if float(t['RUWE']or 10.)>1.30 or float(t['known_max']or 12)>7 or int(t['testq'])<2 or int(t['trainq'])<7:continue
  if t['near_res']!='True' and float(t['sn24'])<8.:continue
  if float(t['prv'])>280. or float(t['nearest'])<45.:continue
  i=image.get(t['KIC'],{})
  if int(i.get('Nc')or 0)>0:continue
  if not i and int(t['multiplicity'])<2:continue
  t.update(imaged=int(bool(i)),telescopes=i.get('Tel',''),tier='broad'if float(t['nearest'])>126. else'close')
  stars.append(t)
 stars.sort(key=lambda t:-float(t['sn16']))
 print('eligible',len(stars),Counter(t['tier']for t in stars))
 for grp in ['broad','close']:
  gs=[r for r in stars if r['tier']==grp]
  print(grp,'total',len(gs),'multi',sum(int(t['multiplicity'])>1 for t in gs),'AO',sum(t['imaged']for t in gs),'sensitive',sum(float(t['sn16'])>12. for t in gs))
  print([(a['KIC'],a['kepler_name'])for a in gs[:5]])
 write(D/'pairs.csv',stars)
if __name__=='__main__':table()
