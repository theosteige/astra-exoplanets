"""Verify a single conditional TESS timing test, with Python standard library only."""
from freeze import *
F=D/'forecast8'
KEY='NGTSJ215347.4-404401';TID='197642547';GAIA='6572726549154291712'
SECTIONS=(28,68,95,105,106)
A='f07663b4ed6c584ee172965c5306b8c08e2f384839c4ee34f740f782d366a598'
C='822948e8b3f7d744a9133cda24c7b2669414ad8de1e96124d222ec23dd0970ba'
def inputs():
 entries=set(SEAL+['allocation.json','allocation.sha256','correction.json','correction.sha256','authorization.json'])
 entries.update('CORRECTION.md verify_correction.py retrieve.py reduce_series.py timing.py windows.c detect.py controls.py identity.py identity.csv association/checks.csv association/crosswalk.json association/neighbors.json mirror/verified.json mirror/all_guard.csv mirror/guards.json mirror/all_tail19.json correct.py eligible.py stress.py dealias.py consensus.py ranking.csv edgecases.py edges.json public.py priormeta.py supplement.py rotation.py ground_clock.py sim8.py ctrl8.py validation8.py score8.py test8.py lock8.py'.split())
 entries.update('forecast8/'+n for n in 'RULE.md quality.json posterior.json positive.json positive.npz simulations.json control.json trial.c'.split())
 entries.update(['reduced/'+KEY+'.npz','reduced/'+KEY+'.json','primary/'+KEY+'.json','dealiased/'+KEY+'.json'])
 for s in ('target.json','confirmed.csv','toi.csv','rotation_keys.csv','dr4.csv','vari_eclipsing_binary.csv','vari_planetary_transit.csv','gaia_exoplanet_candidates.csv','datacite_clean.json','zenodo_clean.json'):
  for ext in ('','.meta.json'):entries.add('literature/'+TID+'/'+s+ext)
 for v in ('screen.json','supplement.json','target.html.meta.json','datacite.json.meta.json','zenodo.json.meta.json'):
  entries.add('literature/'+TID+'/'+v)
 return sorted(entries)
def scope(base):
 assert __debug__ and verify(base)==A and digest(base/'correction.json')==C
 st=table(base/'roster.csv')[7]
 assert st['key']==KEY and st['tic']==TID and st['role']=='science' and st['source_id']==GAIA
 assert not any(v['key']==KEY for v in load(base/'mirror/verified.json'))
 f=load(base/'association/crosswalk.json')[7]
 assert f['key']==KEY and f['aligned']and f['bit_pass']and f['num_pass']
 rec=load(base/('reduced/'+KEY+'.json'))
 assert rec['star']==st and rec['allocation']==A and rec['product']==digest(base/('reduced/'+KEY+'.npz'))
 for pre in ['primary/','dealiased/']:
  result=load(base/(pre+KEY+'.json'));assert result['array']==rec['array_sha256']
 posterior=load(base/'forecast8/posterior.json')
 assert len(posterior)==4
 clock=[]
 for j,k,p,sg in [(0,'dip',4.731135910907474,1),(2,'bright',5.0204784310371595,-1)]:
  q=posterior[j];mode=q['info']['mode']
  assert q['info']['degree']==1 and abs(mode['P']-p)<1.e-10 and mode['sign']==sg
  assert any(v['P']==mode['P']and v['E']==mode['E']and v['D']==mode['h']for v in result[k])
  assert len(q['draws'])==1024
  models=q['draws'][2::4];assert len(models)==256
  clock.append(dict(direction=k,anchor=mode,models=models))
 assert load(base/'forecast8/control.json')['first_gate']
 synthetic=load(base/'forecast8/quality.json')['synthetic']
 assert synthetic['injected']['first_gate']and not synthetic['null']['first_gate']and not synthetic['mirror']['first_gate']
 assert digest(base/'forecast8/positive.npz')==load(base/'forecast8/positive.json')['product']
 rows=[v for v in table(base/'withheld.csv.gz')if v['source_id']==GAIA]
 assert tuple(int(v['sec'])for v in rows)==SECTIONS and all(v['release']=='none'and v['role']=='test'for v in rows)
 for v in rows:
  v['url']=f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={float(st['ra']):.8f}&dec={float(st['dec']):.8f}&x=9&y=9&units=px&sector={int(v['sec'])}"
 return st,clock,rows
def create():
 st,c,r=scope(D);items={n:digest(D/n)for n in inputs()}
 assert not(F/'lock.json').exists()and not(F/'release.json').exists()and not(D/'test8').exists()
 a=dict(utc=stamp(),star=st,families=c,visits=r,rule='forecast8/RULE.md',sealed=items)
 p=F/'lock.json';p.write_text(json.dumps(a,indent=1,allow_nan=False)+'\n')
 (F/'lock.sha256').write_text(digest(p)+'  lock.json\n')
def verify_lock(base=D):
 st,c,r=scope(base);p=base/'forecast8/lock.json';a=load(p);h=digest(p)
 assert a['star']==st and a['families']==c and a['visits']==r and set(a['sealed'])==set(inputs())
 assert (base/'forecast8/lock.sha256').read_text()==h+'  lock.json\n'
 for n,v in a['sealed'].items():assert digest(base/n)==v,n
 return h
if __name__=='__main__':
 if sys.argv[1:]==['--create']:create()
 print(verify_lock(),len(inputs()))
