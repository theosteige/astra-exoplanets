"""Exploratory phase and red-noise challenge of discovery-only candidates. No archive access."""
from evidence import *
from verify_score import phasebank,quarter,selected,summarize
def stress(k,j,root=BASE):
 r=allocation()[0][k];o=load(root/f'clock/{k}_{j}/prediction.json')
 data=list(loaded(k,root/'derived'));u=o['trial'];pred=o['prediction']
 curve=list(selected(dict(KIC=k,skip=False),data));clean=[quarter(*v)for v in curve];clean=[v for v in clean if v is not None]
 results={}
 p,e,d=pred['nominal']
 cen=1.815*float(r['R'])*(p/float(r['M']))**(1/3.)/24.
 for variant,forecast,integrated in [('original',dict(nominal=[u['P'],u['E'],u['d']]),False),('point',pred,False),('integrated',pred,True),('central',dict(nominal=[p,e,cen]),False)]:
  q=phasebank(forecast,clean,integrated=integrated,trials=2700)
  stat=summarize(q);sap=summarize(q,1);sg=lambda v,key:round(v.get(key,0),3)
  print(k,j,variant,'events',stat['n'],'z',sg(stat,'z'),sg(sap,'z'),'depth',sg(stat,'depth'),'phase',sg(stat,'p_phase'),sg(stat,'p_bright'),'mad',sg(stat,'phase_mad'),flush=True)
  results[variant]=dict(pdc=stat,sap=sap,events=q['events'],noise=q['noise'])
 trial=[]
 for rec,raw in zip(data,curve):
  meta,t,s,y=rec;valid=raw[1]
  for n in range(math.ceil((t[0]-e)/p),math.floor((t[-1]-e)/p)+1):
   tm=e+p*n
   count=lambda ts,w:int(sum(abs(ts-tm)<.5*w))
   trial.append(dict(q=meta['q'],n=n,time=tm,full=count(t,d),clean=count(valid,d),central=count(valid,cen),expected=d/LC,expected_central=cen/LC,nearest=min(abs(t-tm)),nearest_clean=min(abs(valid-tm))))
 print('windows',[(x['q'],x['full'],x['clean'],x['central'])for x in trial],flush=True)
 path=root/'challenge';path.mkdir(exist_ok=True)
 (path/f'{k}_{j}.json').write_text(json.dumps(dict(KIC=k,j=j,circular=cen,windows=trial,results=results),indent=1,allow_nan=False)+'\n')
if __name__=='__main__':
 for v in sys.argv[1:]:stress(*map(int,v.split(',')),root=Path(os.environ.get('GAP_ROOT',str(BASE))))
