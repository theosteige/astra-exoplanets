"""Discovery and existing calendar only. Set every trial, sign, mask, and posterior draw before release."""
from family_power import *
from efficiency import gate
from freeze import read
def schedule():
 table=allocation()[0];out=[];notes=[];draws=[];epochs=[];calendar=json.loads(gzip.decompress((BASE/'projection.json.gz').read_bytes()))['details']
 evi={v['KIC']+'_'+v['group']+'_'+v['idx']:v for v in read(BASE/'evidence.csv.gz')}
 dec={v['key']:v for v in read(BASE/'stress_review.csv')}
 for k,r in table.items():
  if not int(r['science']):continue
  v,data=discovery(k)
  reference=next(v for v in read(BASE/'masks.csv')if v['kepid']==str(k)and v['mode']=='hard')
  anchor=dict(label=reference['label'],P=float(reference['period']),E=float(reference['epoch']),d=float(reference['hours'])/24.,sign=1)
  for group in ['linear_dip','linear_bright']:
   assert len(v[group])==16
   for j,u in enumerate(v[group]):
    key=f'{k}_{group}_{j}';idx=len(out)
    assert u['sign']==(1 if group=='linear_dip'else -1) and u['k']==u['j']==0
    nsim=32768 if key in HIGHLIGHT else 3072
    rng=np.random.default_rng(64391000+idx)
    ev,s,de,dp,depth,posterior=conditional(data,u,rng,nsim)
    slots=possible(r,u,de,dp);assert posterior==calendar[key]['posterior']and slots==calendar[key]['calendar']
    # Preserve correlations by sampling rows, not individual marginal quantiles.
    sample=np.column_stack([de,dp,depth])[rng.choice(nsim,512,replace=False)]
    draws.append(sample)
    why=gate(evi[key])[0]
    decision=dec.get(key,{}).get('gate')=='True'
    assert not decision and bool(why)==(key not in HIGHLIGHT)
    if key in HIGHLIGHT:why=['stress.'+z for z in dec[key]['failed'].split()]
    assert why
    out.append(dict(id=idx,key=key,KIC=k,clock=u,slots=slots,discovery_pass=decision,known=anchor,initial_failures=why,discovery_depth=s.get('mean',0.),discovery_sigma=s.get('uncertainty',0.)))
    for x in slots:
     xx=dict(id=idx,key=key,sign=u['sign'],P=u['P'],duration_h=24*u['d'],q=x['q'],cycle=x['n'],BKJD=x['epoch'],lo95=x['spread_h'][0],hi95=x['spread_h'][-1],eligible=int(x['eligible']),margin_h=x['margin_h'],mask_h=x['mask_h'])
     epochs.append(xx)
 assert len(out)==160 and sum(x['discovery_pass']for x in out)==0
 save(BASE/'trial_epochs.csv',epochs)
 (BASE/'trial_index.json').write_text(json.dumps(out,allow_nan=False,indent=1)+'\n')
 # Little-endian IEEE doubles in row-major order, trial then draw then (dE,dP,ppm).
 (BASE/'trial_draws.f64').write_bytes(np.asarray(draws,dtype='<f8').tobytes())
 print('Trials',len(out),'targets',len(set(v['KIC']for v in out)),'planned epochs',len(epochs),'geometric',sum(x['eligible']for x in epochs),'test quarters',sum(len(r['test'].split())for r in table.values()))
if __name__=='__main__':schedule()
