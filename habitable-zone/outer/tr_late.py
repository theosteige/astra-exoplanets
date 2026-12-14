"""Coordinate guard against the late K2 fresh host proposal, static metadata only."""
from tr_propose import *
def run():
    tr_safe()
    s=Path('../k2/tmp/fresh/candidates.csv')
    q=[r for r in fieldlist(s,'epic tid Gaia ra dec ra16 dec16 pmra pmdec clear'.split())if r['clear']=='True']
    if len(q)!=89:raise ValueError('late release')
    f=R/'fresh.csv';write(f,q)
    a=read(R/'stars.csv');tags=set().union(*(labels_only(x)for x in q));sites=[]
    for z in ('','16'):
        for x in q:
            if np.isfinite(num(x['ra'+z])+num(x['dec'+z])):
                sites.extend(track(x,vec(num(x['ra'+z]),num(x['dec'+z]))))
    distances=cKDTree(sites).query(np.vstack([[pos(r,y)for r in a]for y in YEARS]))[0].reshape(len(YEARS),len(a)).min(axis=0)*206265.
    hits=[x['number']for x,dist in zip(a,distances)if labels_only(x)&tags or dist<=400.]
    print('fresh',len(q),'nearest',min(distances),hits)
    if set(map(int,hits))&set(PLANNED):raise ValueError('overlap')
    jwrite(R/'fresh.json',dict(utc=now(),input=dig(s),output=dig(f),nearest=min(distances),blocked=hits,labels=len(tags)))
if __name__=='__main__':run()
