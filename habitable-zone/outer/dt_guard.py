"""Final supplementary proper-motion checks, current fields and prior identity exclusions."""
from dt_static import *
from sp_positions import move,vec
MASKS={'K2-compacts':('../k2/tmp/compacts/guarded.csv',81,'tid','Gaia','cb9761b3827e2e5ea5549321d3658c0ce954df2eef834392ccdda0b1e1c32ca1'),'relay':('../ttv/relay/field_guard.csv',247,'','GaiaDR3','92b70f64628cab9dc5308b64a5690074f6d8eec04855ee8507dbcb6277ec90e6'),'JR':('novelrv/stars.csv',8,'tic','source_id','491513430075294fea53a061f2db8b750701f92fda56561165f014fb5d3ead18')}
def location(x,y):
    w,z=[num(x[k])for k in ('pmra','pmdec')]
    if not np.isfinite(float(x['ra16'])+float(x['dec16'])):raise ValueError('nonfinite')
    if not np.isfinite(w+z):w=z=0.
    return move(float(x['ra16']),float(x['dec16']),w,z,y)
def extra():
    out=[];epochs=[1991.,1997.,2000.,2016.,2019.,2023.,2026.,2028.]
    for role,(path,n,tic,gaia,code)in MASKS.items():
        f=Path(path)
        if dig(f)!=code:raise ValueError('late change '+path)
        rows=[z for z in read(f)if role!='K2-compacts'or z['group_clear']=='True']
        if len(rows)!=n:raise ValueError('guard count')
        coords=np.vstack([location(z,y)for y in epochs for z in rows])
        for star in read(U/'stars.csv'):
            near=min(np.min(dist(pos(star,y),coords))for y in epochs)
            exact=sum(z.get(tic)==star['tic']or z.get(gaia)==star['source_id']for z in rows)
            if near<400. or exact:raise ValueError('new overlap')
            out.append(dict(star=star['hostname'],role=role,identity=int(exact),n=n,minimum=float(near),sha=code))
    return out
def run():
    a=extra()
    if not(U/'last.csv').exists()and not(U/'time_lock.json').exists():write(U/'last.csv',a)
    print(len(a),min(x['minimum']for x in a))
if __name__=='__main__':run()
