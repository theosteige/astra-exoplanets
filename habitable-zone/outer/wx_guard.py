"""Reciprocal identifier/position guard for the two additional roster directions."""
from wx_predict import *
from nr_guard import track,ids
from uv_positions import pos,sky,cKDTree
def run():
    if (W/'forecast.json').exists():raise FileExistsError
    stars=read(UV/'identities.csv');v=[];n=len(stars)
    a=np.vstack([[pos(r,t)for r in stars]for t in (1998.,2000.,2004.,2008.,2016.,2022.,2027.)])
    labels=set().union(*(ids(q)for q in stars))
    for name,p in [('extended19',Path('../k2/design/extended19/sample.csv')),('resolved',Path('../ttv/resolved/metadata.csv'))]:
        if name=='extended19'and dig(p)!='7c9f5e65d3ac8cfa4672c025af84502e1c614884861392adb308edb3bafe4e5d':raise ValueError('roster')
        table=read(p);records=[];links=set()
        for r in table:
            z={k:r[k]for k in ('TIC','tid','Gaia','GaiaDR3','ra','dec','ra16','dec16','pmra','pmdec')if k in r}
            if z.get('GaiaDR3'):z['gaia_dr3_id']=z['GaiaDR3']
            if z.get('ra16'):z['ra']=z['ra16'];z['dec']=z['dec16']
            links.update(ids(z));u=sky(z)
            if u is None:raise ValueError('position')
            records.extend(track(z,u))
        q=cKDTree(records).query(a)[0].reshape(7,n).min(axis=0)*206265.
        tag=labels&links
        if tag or q.min()<=400.:raise ValueError('overlap')
        v.append(dict(roster=name,n=len(table),expanded=len(records),sha=dig(p),minimum=min(q),hits=len(tag)))
    write(W/'reciprocal.csv',v);print(v)
if __name__=='__main__':run()
