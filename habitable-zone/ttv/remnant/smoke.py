"""Exercise the signed pipeline with artificial times and injected curves, without any observation loader."""
from pathlib import Path
import sys,types,numpy as np
def run():
 assert 'discovery'not in sys.modules
 fake=types.ModuleType('discovery')
 fake.BASE=Path(__file__).resolve().parent;fake.allocation=fake.load=fake.atomic=fake.digest=fake.utc=fake.H=None
 fake.loaded=lambda k,disk:iter(curves[k])
 sys.modules['discovery']=fake
 from design import rows,read
 from checkpoint import scale,hardfit,wide_data
 from filtering import prepare,LC
 from evidence import observations,measure,evaluate
 from efficiency import gate
 rng=np.random.default_rng(239005)
 curves={}
 cal={int(r['q']):(float(r['start']),float(r['end']))for r in rows(fake.BASE/'calendar.csv')}
 pilots={v['KIC']:v for v in rows(fake.BASE/'roster.csv')if v['science']=='1'}
 samples=read(fake.BASE/'injection_plan.json')['plans']
 for k,pilot in pilots.items():
  q=int(k);rows0=[]
  for j in map(int,pilot['train'].split()):
   a,b=cal[j];t=np.arange(a+.15,b-.15,LC)
   y=rng.normal(0.,200.,len(t))+125.*np.sin(2.*np.pi*t/7.3)
   rows0.append((dict(q=j,CROWDSAP=.92),t,1.e4*(1.-.92e-6*y),1.e4*(1.-1.e-6*y)))
  curves[q]=rows0;model=next(t for t in samples if t['KIC']==k and t['Rp']==2.30)
  for sign in [1,-1]:
   a=dict(model,sign=sign)
   data=prepare(q,None,(model,sign));expanded=wide_data(q,fake.BASE,(model,sign))
   obs=observations(data,a);basic=measure(obs);invert=measure(observations(data,dict(a,sign=-sign)))
   assert basic['events']>=3 and basic['nominal']>6. and abs(invert['nominal']+basic['nominal'])<1e-6
   fitted=evaluate(data,q,pilot,a);stress=scale(data,a)[-1];hard=hardfit(expanded,q,a)
   print(k,sign,basic['events'],round(basic['nominal'],3),hard['events'],round(hard.get('nominal',0.),3),round(stress['median_robust'],3))
if __name__=='__main__':run()
