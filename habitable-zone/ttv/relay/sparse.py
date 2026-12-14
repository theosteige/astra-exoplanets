"""Postselection audit of an incompletely covered discovery epoch on KIC 10454632. No verification data."""
from freeze import *
import statistics,math,struct,ast
def run():
 k=10454632;lock=verify();source=load(D/'derived/10454632.json')
 assert source['KIC']==k and source['allocation']==lock
 rates=load(D/'scan/10454632.json');assert rates['allocation']==lock and rates['arrays']==source['array_sha256']
 u=rates['linear_dip'][2];assert abs(u['P']-134.81629437524938)<1.e-10
 ep=u['E']-u['P']*2.
 ledger={int(r['quarter']):r for r in read(D/'roles.csv.gz')if int(r['KIC'])==k and r['role']=='train'}
 assert set(ledger)==set(v['q']for v in source['sources'])
 assert all(v['sha256']==ledger[v['q']]['seen_sha']for v in source['sources'])
 p=D/'derived/10454632.npz';assert digest(p)==source['product']
 with zipfile.ZipFile(p)as tab:
  def unpack(col,dtype):
   x=tab.read(col+'.npy');assert x[:8]==b'\x93NUMPY\x01\x00'
   m=10+int.from_bytes(x[8:10],'little');meta=ast.literal_eval(x[10:m].decode())
   assert meta['descr']==dtype and not meta['fortran_order']
   return struct.unpack('<'+str(meta['shape'][0])+('I'if dtype=='<u4'else'f'),x[m:])
  t,pdc,sap=unpack('t','<u4'),unpack('p','<f4'),unpack('s','<f4')
 values=[(a/1e6-ep,b,c)for a,b,c in zip(t,pdc,sap)if abs(a/1e6-ep)<1.2]
 summary={}
 for i,key in [(1,'PDC'),(2,'SAP')]:
  scale=statistics.median(z[i]for z in values);delta=[(24.*z[0],1.e6*(1.-z[i]/scale))for z in values]
  above=[v for v in delta if v[0]<-.5*24.*u['d']];below=[v for v in delta if v[0]>.5*24.*u['d']]
  inside=[v for v in delta if abs(v[0])<=.5*24.*u['d']]
  print(key,len(values),len(above),len(below),len(inside),inside[:2],above[-1:],below[:1])
  summary[key]=dict(cadences=delta,before=len(above),after=len(below),inside=inside)
 obj=dict(kic=k,quarter=7,center=ep,period=u['P'],measurements=summary,role='Discovery only. Pulse excluded from official fit for sparse sampling.')
 (D/'sparse.json').write_text(json.dumps(obj,indent=1)+'\n')
if __name__=='__main__':run()
