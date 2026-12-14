"""Cross-match retained signed peaks to published exoplanet clocks."""
import csv,io
from pathlib import Path
BASE=Path('findings/isolated')
def read(path):
 with path.open()as f:return list(csv.DictReader(f))
def run():
 peaks=read(BASE/'peaks.csv');targets={r['epic']for r in read(BASE/'sample.csv')if r['control']}
 result=[]
 for q in read(Path('design/history.csv')):
  if q['epic']not in targets or q['default_flag']!='1'or q['disposition']!='CONFIRMED'or not q['pl_orbper']or not q['pl_tranmid']:continue
  t=float(q['pl_tranmid'])-2454833.;p=float(q['pl_orbper'])
  if abs(t)>50000 or p<=0:continue
  row=dict(epic=q['epic'],name=q['pl_name'],period=p,epoch_bkjd=t)
  for sign,name in [(1,'dim'),(-1,'bright')]:
   accepted=[]
   for v in peaks:
    if v['epic']!=q['epic']or int(v['sign'])!=sign:continue
    dt=(float(v['tc'])-t+.5*p)%p-.5*p
    if abs(dt)<.65*float(v['duration_d']):accepted.append(float(v['quick_z']))
   row[name+'_n']=len(accepted);row[name+'_best']=max([0.]+accepted)
  result.append(row)
 dest=BASE/'controls.csv';out=io.StringIO();w=csv.DictWriter(out,list(result[0]),lineterminator='\n');w.writeheader();w.writerows(result)
 b=out.getvalue().encode()
 if dest.is_file():assert b==dest.read_bytes()
 else:dest.write_bytes(b)
 print(len(result),'clocks',sum(q['dim_n']>0 for q in result),'dips',sum(q['bright_n']>0 for q in result),'brightenings')
if __name__=='__main__':run()
