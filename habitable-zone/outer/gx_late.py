"""Small amendment for Kepler-gap proposal and other post-census metadata rosters."""
from gx_cross import *
def run():
    safe();a=pool();q=np.array([pos(t,2016.)for t in a]);rows=[]
    for path,sha,n in [('../ttv/gap/proposal.csv','f36cbf02c627e604234d076697e6618e180c90e5673ffd84c47c74a81a273a46',39),('../ttv/ngts/mirror/all_guard.csv','8664fa11a69210eb0cc2aae37b1b4b7beeb86147dd019e8094d79bb8522e584d',113)]:
        f=Path(path)
        if dig(f)!=sha:raise ValueError(path)
        fields=[k for k in 'source_id TIC GaiaDR3 tic tid ra dec ra16 dec16 pmra pmdec'.split()if k in columns(f)];t=fieldlist(f,fields)
        if len(t)!=n:raise ValueError('new scope')
        tags=set().union(*(labels_only(r)for r in t));p=cKDTree(np.array([coords(r)for r in t]))
        v=np.array([pos(r,j)for j in YEARS for r in a]);d=p.query(v)[0].reshape(len(YEARS),len(a)).min(axis=0)*206265.
        z=[r['source_id']for r,x in zip(a,d)if x<=400. or ids(r)&tags]
        rows.append(dict(path=path,sha256=sha,rows=n,nearest=min(d),nconflict=len(z),blocked=' '.join(z)))
    write(U/'late.csv',rows);print(rows)
if __name__=='__main__':run()
