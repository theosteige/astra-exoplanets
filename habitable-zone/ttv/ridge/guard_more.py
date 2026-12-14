"""New assignments since the role lock. Check both Gaia IDs and all pairs of epochs."""
from protect import *
def run():
 p=S/'k2/design/reseed/sample.csv'
 assert digest(p)=='8b5018c45e4be25532161800dc0d763120d0d6ad8e5b823c210d5a8559cb7cb2'
 r=pd.read_csv(D/'roster.csv');u=pd.read_csv(p)
 reg=use(r);other=use(u)
 assert len(u)==72 and len(reg)==200 and not set(r.source_id)&set(u.Gaia) and not set(r.source_id)&set(u.source_id)and not set(r.tic)&set(u.tid)
 d={}
 for i in [-16.,0.,3.,6.,11.]:
  for j in [-16.,0.,3.,6.,11.]:
   d[f'{i:g}_{j:g}']=float(206264.806*cKDTree(xyz(other,i)).query(xyz(reg,j))[0].min())
 assert min(d.values())>315
 result=dict(path=tag(p),sha256=digest(p),roster=digest(D/'roster.csv'),degrees=False,minimum_arcsec=min(d.values()),checks=d)
 print(result['minimum_arcsec'])
 dest=D/'additional.json'
 if dest.exists():assert read(dest)==result
 else:write(dest,result)
if __name__=='__main__':run()
