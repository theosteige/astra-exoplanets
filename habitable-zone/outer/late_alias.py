"""Discovery-only cycle-count diagnostic. It never chooses or modifies held-out trials."""
import json,gzip,math,functools,csv
from types import SimpleNamespace
from late_roster import LATE,save
from late_scan import ds,triage
from common import flux_at
def sources():
 if (LATE/'survey.jsonl.gz').exists():
  with gzip.open(LATE/'survey.jsonl.gz','rt')as f:
   for line in f:yield json.loads(line)
 else:
  for p in sorted((LATE/'survey').glob('*.json')):yield json.loads(p.read_bytes())
def run():
 hosts=ds.info()[0];table=[]
 for src in sources():
  t=src['tic'];h=hosts[t]
  trials=[(j,r)for j,r in enumerate(src['screen'])if r['usable']]
  if not trials:continue
  seq=ds.rawseq(t);assert sorted(seq)==src['sectors']
  for j,x in trials:
   keys=[e['n']for e in json.loads(x['details'])];base=min(keys)
   gap=functools.reduce(math.gcd,[n-base for n in keys])
   assert gap>=1
   label=('dip'if x['sign']>0 else'bright')+f'_{t}_{j}'
   anchor=x['epoch']+x['p']*base
   divisors=sorted(set(range(1,13))|set(range(max(1,gap-8),gap+9))|{2*gap,3*gap,4*gap})
   for k in divisors:
    p=x['p']*gap/k
    if not 5<=p<=max(h.p_out,400.):continue
    alias=SimpleNamespace(p=p,epoch=anchor,hours=x['hours'],sign=x['sign'],depth=x['depthgp'])
    a=triage.assess(seq,alias);assert a
    count=a['nvis']-len(keys)
    assert count>=0
    if k==gap:assert abs(a['zc']-x['zc'])<.05
    row=dict(clock=label,tic=t,primary=k==gap,gcd_cycles=gap,divider=k,p_days=p,hz='optimistic'if h.p_in<=p<=h.p_out else'outside',flux=flux_at(p,h.rad,h.mass,h.teff),n=a['nvis'],extra=count,zc=a['zc'],gain_frozen_depth=a['dln_fixed'],gain_reversed=a['dln_minus'],nominal_hours=h.tau*24*p**(1./3.))
    table.append(row)
   print(label,'gcd',gap,'survey-indistinguishable periods',[round(v['p_days'],5)for v in table if v['clock']==label and v['extra']==0],flush=True)
 if table:save('alias_diagnostic.csv',table)
if __name__=='__main__':run()
