"""Check the first science forecast and optionally replay its single C16 test."""
from heldout import *
BASE=Path('findings/epic211756629')
PLAN='a4cea85990e2130727d147898645cff9d4e2767e2843a120043ba24e0c452820'
REGISTER='e5ddecd0b408e726fc69edbb16f9457aca8f4b77fb9014766f3d8c28121a69b4'
RESULT='d5a12005f33200d6f2581fa4147b7fde2faf2d7bd064c072f9660120ac7333ff'

def verify_inputs():
 for name,expected in [('registration.json',REGISTER),('c16/seal.json',PLAN)]:
  p=BASE/name;b=p.read_bytes()
  if sha(b)!=expected:raise RuntimeError(name+' changed')
  for key,digest in json.loads(b)['inputs'].items():
   if sha(Path(key).read_bytes())!=digest:raise RuntimeError(key+' changed')
 return True

def classify(x):
 if x['status']!='ok':return 'inconclusive'
 v=x['predictive'];rows={item['cycle']:item for item in x['at_median']if item}
 if any(j not in rows or rows[j]['n']<3 for j in [30,31]):return 'inconclusive'
 a,b=[rows[j]for j in [30,31]]
 valid=v['corrected']>=4.5 and v['phase_rank']<=.003
 valid &= min(a['z'],b['z'])>=1.5 and abs(a['depth']-b['depth'])<=3.*math.hypot(a['err'],b['err'])
 return 'recovery'if valid else 'miss'

def verify(online=False):
 verify_inputs();c=BASE/'c16';path=c/'results.json'
 if sha(path.read_bytes())!=RESULT:raise RuntimeError('outcome file changed')
 x=json.loads(path.read_text())[0];v=json.loads((c/'predictions.json').read_text())[0]
 assert x['seal_sha256']==PLAN and x['epic']==v['epic']==211756629 and x['campaign']==16 and v['test']==[16]
 assert classify(x)=='miss'
 if online:
  r=sample()[211756629]
  for source in v['fit']['files']:
   _,q=retrieve(r.epic,source['camp']);assert q['sha256']==source['sha256']
  draws=np.loadtxt(c/v['draws'],skiprows=1,delimiter=',')
  a,q=fit(r,v['discovery'])
  np.testing.assert_allclose(a,draws,rtol=1.e-6,atol=1.e-8)
  def approved(e,c):return e==211756629 and c==16 and verify_inputs()
  raw_bytes,q=retrieve(r.epic,16,'test',verifier=approved)
  assert q['sha256']==x['source']['sha256']
  t,y=masked(r,*series(raw_bytes));yhat=prediction(16,t,y,draws,v['sign'])
  assert classify(yhat)==classify(x)
  for k in ['corrected','phase_rank','predicted_z','measured_depth']:
   np.testing.assert_allclose(yhat['predictive'][k],x['predictive'][k],rtol=1.e-6,atol=2.e-6)
  for a,b in zip(yhat['at_median'],x['at_median']):
   for k in ['cycle','n','depth','err','z']:
    np.testing.assert_allclose(a[k],b[k],rtol=1.e-6,atol=2.e-6)
 print('EPIC 211756629 C16',classify(x),'score',x['predictive']['corrected'],'phase rank',x['predictive']['phase_rank'],flush=True)
if __name__=='__main__':verify('--retrieve'in sys.argv)
