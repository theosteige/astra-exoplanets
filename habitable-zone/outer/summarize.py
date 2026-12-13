"""Aggregate counts in the last discovery reduction per target and primary held-out results."""
from pathlib import Path
import csv,collections,json,hashlib,sys,datetime,math,importlib.metadata as M
def read(f):
 with open(f,newline='')as h:return list(csv.DictReader(h))
def sig(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def pool(path):
 a=read(path);return {k:{'rows':len(q),'hosts':len(set(x['tic']for x in q))}for k,q in [('dip',[x for x in a if float(x['sign'])>0]),('bright',[x for x in a if float(x['sign'])<0])]}
def summarize():
 x={}
 for mode in ['archive','cache','supplement','tglc']:
  for p in sorted((Path('survey')/mode).glob('*.json')):
   r=json.loads(p.read_bytes());assert sig(p.with_suffix('.csv'))==r['src']
   assert int(p.stem)==r['tic'] and r['mode']==mode
   x[r['tic']]=r
 s=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),python=sys.version.split()[0],versions={k:M.version(k)for k in ['numpy','pandas','scipy','astropy','requests','pyarrow']})
 s['inventory']=len(read('target_list.csv'));s['targets_processed']=len(x);s['cohort']=dict(collections.Counter(r['mode']for r in x.values()))
 s['visits']=sum(len(r['sectors'])for r in x.values())
 s['cadences']=sum(r['nobs']for r in x.values());s['hosts_with_peaks']=sum(r['nrows']>0 for r in x.values())
 s['n_having_visits']={str(n):sum(len(r['sectors'])>=n for r in x.values()) for n in [1,2,3,4,8,12,24]}
 s['trial_clocks']=sum(r['nrows']for r in x.values())
 s['sgn_survey']={n:pool(n+'.csv')for n in ['ranked','leads','screen','native']}
 s['excluded_by_history']=sum(bool(x['history'])for x in read('prior_access.csv'))
 s['control_matches']=dict(collections.Counter(q['match']for q in read('control_summary.csv')))
 s['corrected_matches']=dict(collections.Counter(q['match']for q in read('control_corrected_summary.csv')))
 s['telescope_products']={}
 for label in ['observations','supplemental','tglc_data']:
  f=list(Path(label).glob('*/*.npz'))
  s['telescope_products'][label]=dict(collections.Counter(json.loads(p.with_suffix('.json').read_bytes())['method']for p in f))
 if Path('heldout/tests_scored.csv').exists():
  q=read('heldout/tests_scored.csv')
  s['heldout']={}
  for ty in ['dip','bright','control']:
   z=[r for r in q if r['type']==ty];sel=[r for r in z if int(r['test_n'])>0]
   s['heldout'][ty]=dict(clocks=len(z),hosts=len(set(r['tic']for r in z)),covered=len(sel),visited_hosts=len(set(r['tic']for r in sel)),gain_positive=sum(float(r['t_dln_fixed'])>0 for r in sel),gain_ge2=sum(float(r['t_dln_fixed'])>=2 for r in sel),screen_hits=[r['clock']for r in z if r['screen_hit']=='True'])
  s['declared_visits']=len(set((r['tic'],r['sector'])for r in read('prospective/tests.csv')))
  s['obtained_visits']=len(list(Path('heldout').glob('*/*/*.npz')))
 Path('survey_summary.json').write_text(json.dumps(s,sort_keys=True,indent=2)+'\n')
 print(json.dumps({k:s[k] for k in ['targets_processed','visits','cadences','hosts_with_peaks','cohort','trial_clocks']},indent=1))
 if 'heldout'in s:print(s['heldout'])
if __name__=='__main__':summarize()
