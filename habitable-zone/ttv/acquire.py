"""Kepler timing discovery subset. No verification data accepted."""
from catalogs import *
import numpy as np
D=Path('train')
S='f1a051ab4137396dce858c2f0ea180dc64c2cad5fd9044949929048a347ae32b'
def check():
 assert digest('split.json')==S
 l=load('split.json')
 for n,h in l['sha256'].items():assert digest(n)==h,n
 assert l['source']=='J/ApJS/225/9/table3'and l['discovery']=='<1090'
 return l
def parse(b,allowed):
 assert b'#ERROR'not in b and b'table3'in b
 d=pd.read_csv(io.BytesIO(b),sep='\t',comment='#',dtype=str).iloc[2:].copy()
 assert all(k in d for k in ['KOI','N','tn','O-C','e_O-C','f_O-C'])
 for k in ['KOI','N','tn','O-C','e_O-C']:d[k]=pd.to_numeric(d[k])
 d['f_O-C']=d['f_O-C'].fillna('').str.strip()
 assert not d.duplicated(['KOI','N']).any()
 assert np.isfinite(d.tn).all()and(d.tn<1090).all()
 assert {f'{v:.2f}' for v in d.KOI}<=set(allowed)
 return d
def acquire(n,allowed,lk):
 assert set(allowed)<=set(lk['allowed'])
 params={'-source':lk['source'],'-out':'KOI,N,tn,O-C,e_O-C,f_O-C','-out.max':'unlimited','KOI':','.join(allowed),'tn':lk['discovery']}
 p=D/f'{n:02}.tsv'
 m=Path(str(p)+'.meta.json')
 if p.is_file()and m.is_file():
  b=p.read_bytes();assert sha(b)==load(m)['sha256']
  return parse(b,allowed)
 qc=D/f'QUARANTINE_{n:02}.json'
 assert not qc.is_file()
 start=utc();r=requests.get(V,params=params,timeout=(7,50),headers={'User-Agent':'PublicSurveyResearch/1.0 Kepler individual timing survey'});r.raise_for_status()
 b=r.content
 obj=dict(url=r.url,requested=start,received=utc(),n=len(b),sha256=sha(b),permitted=allowed,lock=S)
 try:d=parse(b,allowed)
 except Exception as ex:
  save(qc,dict(**obj,error=type(ex).__name__));raise RuntimeError('Unusable batch, see '+str(qc))
 p.write_bytes(b);save(m,obj)
 return d
def main():
 l=check();D.mkdir(exist_ok=True)
 meta=pd.read_csv('sample.csv').query('request')
 controls=['137.01','137.02']
 remaining=sorted(set(l['allowed'])-set(controls),key=float)
 batches=[controls]+[remaining[i:i+9]for i in range(0,len(remaining),9)]
 results=[]
 for n,a in enumerate(batches):
  if '--probe' in sys.argv and n>0:break
  d=acquire(n,a,l)
  assert not d.empty
  print(n,len(d),d.KOI.nunique(),d.tn.min(),d.tn.max(),'missing',set(a)-{f'{x:.2f}' for x in d.KOI})
  results.append(d)
  if not n: print(d.iloc[:3].to_string(index=False))
  time.sleep(.25)
 if '--probe' in sys.argv:return
 d=pd.concat(results,ignore_index=True).sort_values(['KOI','N'])
 assert not d.duplicated(['KOI','N']).any()
 groups=d.groupby('KOI').size().reindex(meta.KOI,fill_value=0)
 assert (groups.values<=meta.ntimes.values).all()
 d.to_csv('discovery.csv',index=False,float_format='%.12g')
 save('acquired.json',dict(split=S,utc=utc(),discovery_sha256=digest('discovery.csv'),n=len(d),source_sha256={str(p):digest(p)for p in sorted(D.glob('*'))}))
 print('TOTAL',len(d),d.KOI.nunique(),d.tn.max())
if __name__=='__main__':main()
