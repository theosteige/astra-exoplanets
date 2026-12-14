"""Additional guard imposed after registration. No interactions with the detector."""
from map_guard import *
def compare():
 p=D.parent.parent/'k2/design/return19/sample.csv'
 assert digest(p)=='9f4069db5f2a1077b38be7d6e8d22097d5a6322a884b8e01138c53d143de4b38'
 h=pd.read_csv(p);g=pts(h);assert len(g)==40
 targets={'roster':table(D/'roster.csv'),'alternates':table(MIR/'all_guard.csv'),'labels':load(MIR/'verified.json')}
 a,b,u,v=g.T;out=dict(hash=digest(p),rows=len(g),minima={})
 for key,ls in targets.items():
  t=xyz([float(x['ra'])for x in ls],[float(x['dec'])for x in ls]);sep=1.e10
  for dt in [-16.,0.,10.]:
   h=xyz(a+dt*u/3.6e6/np.cos(np.deg2rad(b)),b+dt*v/3.6e6)
   val=np.arccos(np.clip(t@h.T,-1.,1.)).min()*206264.806248
   sep=min(sep,val)
  out['minima'][key]=round(float(sep),4);assert sep>315.
 return out
if __name__=='__main__':
 a=compare();print(a)
 write(MIR/'return19.json',(json.dumps(a,indent=1)+'\n').encode())
