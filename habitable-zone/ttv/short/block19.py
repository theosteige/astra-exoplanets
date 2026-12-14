"""Post-allocation audit of repeated K2 directions within an existing guard. No flux."""
from guards import *
def prior():
 path=S/'k2/design/block19/sample.csv'
 assert digest(path)=='e2785f9c7e9481443b2ef2807595e47be538b8294fe5d7ee2b3cbc669c32754f'
 new=pd.read_csv(path,dtype=str,usecols=['epic','tid','Gaia','ra16','dec16','pmra','pmdec'])
 old=pd.read_csv(path.parent.parent/'blocked/sample.csv',dtype=str,usecols=['epic'])
 assert set(new.epic)<=set(old.epic)
 z=pd.read_csv(D/'roster.csv',dtype=str)
 from motion import fields
 g=fields();u=np.array([[float(g[k][0][v]or 0.)for v in ['ra','dec','pmra','pmdec']]for k in z.KIC])
 b=new[['ra16','dec16','pmra','pmdec']].astype('float64').fillna(0.).to_numpy()
 d=np.min(distance(u,b));assert d>315. and not set(z.dr4)&set(new.Gaia)and not set(z.TIC)&set(new.tid)
 r=dict(sha256=digest(path),count=len(new),inside_previous=True,min_arcsec=d,no_identity_overlap=True)
 (D/'block19.json').write_text(json.dumps(r,indent=1)+'\n');print(r)
if __name__=='__main__':prior()
