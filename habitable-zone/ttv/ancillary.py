"""Retrieve public outlier and overlapping-planet flags on discovery rows only."""
from acquire import *
def run():
 l=check();v=pd.read_csv('discovery.csv')
 assert digest('discovery.csv')==load('acquired.json')['discovery_sha256']
 batches=sorted(D.glob('*.tsv.meta.json'));res=[]
 for n,m in enumerate(batches):
  allowed=load(m)['permitted'];assert set(allowed)<=set(l['allowed'])
  params={'-source':l['source'],'-out':'KOI,N,tn,Out,Over','-out.max':'unlimited','KOI':','.join(allowed),'tn':l['discovery']}
  p=f'flags_{n:02}.tsv'
  b=fetch(p,V,params);assert b
  d=read(p.replace('.tsv','')).apply(pd.to_numeric)
  assert (d.tn<1090).all()and set(d.KOI)<=set(map(float,allowed))
  res.append(d)
 q=pd.concat(res,ignore_index=True).sort_values(['KOI','N'])
 assert len(q)==len(v)
 for k in ['KOI','N','tn']:assert np.allclose(q[k],v[k],atol=1e-7,rtol=0)
 q.to_csv('flags.csv',index=False,float_format='%.12g')
 print(q.Out.value_counts().to_dict(),q.Over.value_counts().to_dict(),digest('flags.csv'))
if __name__=='__main__':run()
