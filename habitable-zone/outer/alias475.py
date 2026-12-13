"""Post-test alias diagnosis of the highest-scoring non-control trial.
Use already-opened TESS data exclusively. Do not change any original test result.
"""
from common import *
import search,triage,lock_batch,acquire_tests
from types import SimpleNamespace
import csv
T=100608026;OUT=Path('alias475')
def getseq(raw=False):
 seq=search.load(T,'archive',8.2617663,raw)
 assert 87 not in seq
 file=Path(f'heldout/qlp/{T}/087.npz');m=json.loads(file.with_suffix('.json').read_bytes())
 assert sha(file.read_bytes())==m['extracted_sha'] and m['tic']==T and m['sector']==87
 with np.load(file)as a:
  seq[87]=search.clean(a['t'],a['raw'if raw else'f'],search.info()[0][T],[])
 return seq
def run():
 lock_batch.verify();acquire_tests.verify()
 OUT.mkdir(exist_ok=True)
 row=next(x for x in csv.DictReader(open('heldout/tests_scored.csv'))if x['clock']=='dip_100608026_20')
 assert row['screen_hit']=='False'
 h=float(row['hours']);d=float(row['depth_ppm']);p=float(row['p']);e=float(row['t0_bjd'])-2457000.
 # Use the catalog and published S98 TCE clocks without a new period or epoch fit.
 cases=[('HZ',p,e,h),('TOI',8.26176630022218,1442.486555,2.56633),('TCE',8.25981,3993.95,2.56633),('half',8.25981,3993.95+8.25981*.5,2.56633),('P_over_19.5',p/19.5,e+11*p,2.56633)]
 byevent=[];summary=[];cross=[]
 for raw in [False,True]:
  seq=getseq(raw)
  for name,pp,ee,D in cases:
   obj=SimpleNamespace(p=pp,epoch=ee,hours=D,depth=d,sign=1.)
   for label,secs in [('early',[5,6,32,33]),('S87',[87]),('later',[98,107,108,109])]:
    sub={s:v for s,v in seq.items()if s in secs}
    a=triage.assess(sub,obj)
    if not a:continue
    events=json.loads(a.pop('details'))
    for r in events:
     byevent.append(dict(raw=raw,name=name,group=label,**r))
     if name=='HZ'and not raw:
      cross.append(dict(sector=r['sec'],btjd=r['btjd'],cycles_hz=r['n'],TCE_nearest_n=round((r['btjd']-3993.95)/8.25981),TCE_offset_hours=24*phase(r['btjd'],8.25981,3993.95),half_TCE_offset_hours=24*phase(r['btjd'],8.25981,3993.95+8.25981/2.),TOI_offset_hours=24*phase(r['btjd'],8.26176630022218,1442.486555)))
    summary.append(dict(raw=raw,name=name,group=label,p=pp,epoch_btjd=ee,hours=D,**a))
   # Each point in this fit excludes the nominal 161-day events, so it checks whether
   # the faster clock predicts additional decreases in the same visits.
   if name=='TCE':
    sub={s:v for s,v in seq.items() if s in [87,98,107,108,109]}
    supp={s:(t[abs(phase(t,p,e))>2.2*h/24],y[abs(phase(t,p,e))>2.2*h/24],cad,wn)for s,(t,y,cad,wn)in sub.items()}
    a=triage.assess(supp,obj)
    if a:
     a.pop('details')
     summary.append(dict(raw=raw,name=name,group='S87+_exclude_HZ',p=pp,epoch_btjd=ee,hours=D,**a))
 q=pd.DataFrame(summary);q.to_csv(OUT/'per_clock.csv',index=False)
 pd.DataFrame(byevent).to_csv(OUT/'per_event.csv',index=False)
 pd.DataFrame(cross).to_csv(OUT/'crossings.csv',index=False)
 show=q[(q.name.isin(['TCE','TOI','HZ']))&((~q.raw)|(q.group=='S87+_exclude_HZ'))]
 print(show['raw name group nvis ntwo nthree depthgp sgp zc leave dln_fixed'.split()].round(2).to_string(index=False))
 print(pd.DataFrame(cross).round(4).to_string(index=False))
if __name__=='__main__':run()
