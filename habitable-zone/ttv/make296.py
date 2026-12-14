"""Prepare a portable, individual-event-only prediction file before any unblinding."""
from metadata import *
import numpy as np
O=Path('pre296')
MODES=['quality','clean','base','delete11']
def make():
 assert not(O/'lock.json').exists()
 for f in ['split.json','acquired.json']:
  x=load(f)
  for k,v in x.get('sha256',x.get('source_sha256',{})).items():assert digest(k)==v
 assert digest('discovery.csv')==load('acquired.json')['discovery_sha256']
 assert digest('flags.csv')=='0b8b1b19b68441e1c9b40f9f19b802cc0eede3797cbd29b07cff7e8413d015c3'
 fs={v['mode']:v for v in load('forward296.json')};g={v['mode']:v for v in load('test_sources.json')}
 assert set(g)==set(MODES)
 meas=fs['quality']['measurements']
 sel=[i for i,v in enumerate(meas)if v[0]>=3]
 ref=np.array([meas[i][2]for i in sel])
 anchor=ref+np.asarray(g['quality']['linear']['shift'])/1440.
 keys=[(meas[i][0],meas[i][1])for i in sel]
 assert keys==[(3,j)for j in [*range(31,40),42]]+[(4,j)for j in range(17,21)]
 rows=[dict(koi='1422.05'if j==3 else'1422.04',N=k,extrapolated_tn=float(t),anchor=float(r),floor=15. if j==3 else 20.)for (j,k),t,r in zip(keys,ref,anchor)]
 models={k:{}for k in ['linear','known','a44','a49','a55','mirror44','mirror49']}
 for mode in MODES:
  xi=fs[mode];ex=g[mode];observed=xi['measurements']
  assert keys==[(observed[i][0],observed[i][1])for i in sel]
  t=np.array([observed[i][2]for i in sel])
  if mode in ('clean','base'):src=[z for z in load('full296.json')if z['mode']==mode and z['loss']=='linear'and z.get('P',0)<51]
  else: src=[z for z in load('quality.json')if z['num']==1422 and z['mode']==mode]
  assert len(src)==3 and all(x['converged']for x in src)
  modelset=[('linear',ex['linear'],{}),*zip(['known','a44','a49'],xi['cases'],src)]
  if ex['fit55']['converged']:modelset.append(('a55',ex['s55'],ex['fit55']))
  for name,z,solution in modelset:
   idx=sel if name!='linear'else list(range(len(sel)))
   mu=(t-anchor)*1440+np.array(z['shift'])[idx]
   c=np.asarray(z['cov'])[np.ix_(idx,idx)];c=(c+c.T)/2.
   assert np.isfinite(mu).all()and np.isfinite(c).all()and np.linalg.eigvalsh(c).min()>-1e-5
   props={k:solution[k]for k in ('P','mass','Perr','Merr','phase','chi','cost','ecc0','mass0','x')if k in solution}
   if 'P'in props:
    props.update(edge_on_centers=z['epochs'],edge_on_sigma_days=z['hidden_sigma_days'])
   models[name][mode]=dict(mean=mu.tolist(),cov=c.tolist(),fit=props)
  for tag in ['44','49']:
   a=models['a'+tag][mode]
   mr=2*np.array(models['known'][mode]['mean'])-np.array(a['mean'])
   models['mirror'+tag][mode]=dict(mean=mr.tolist(),cov=a['cov'])
 assert len(models['a55'])>=2
 bundle=dict(offset=2454900,units='BJD minus 2454900. All chart offsets in minutes, covariances in minutes squared.',rows=rows,models=models)
 save(O/'prediction.json',bundle)
 print({k:len(v)for k,v in models.items()})
 with (O/'forecast.csv').open('w')as fp:
  w=csv.writer(fp);w.writerow(['koi','N','anchor','floor_min','model','training','delta_min','model_sd_min','pred_BJD_minus_2454900'])
  for name,by in models.items():
   for mode,u in by.items():
    for i,r in enumerate(rows):
     w.writerow([r['koi'],r['N'],f"{r['anchor']:.9f}",r['floor'],name,mode,f"{u['mean'][i]:.6f}",f"{np.sqrt(u['cov'][i][i]):.6f}",f"{r['anchor']+u['mean'][i]/1440:.9f}"])
if __name__=='__main__':make()
