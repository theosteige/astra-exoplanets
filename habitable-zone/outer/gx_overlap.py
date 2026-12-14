"""Nominal field-centre comparisons only for released static imaging metadata."""
from gx_active import *
from gx_ground import GROUND
def evaluate():
    safe();p=GROUND/'objects.csv.gz'
    if dig(p)!=json.loads((GROUND/'objects.json').read_bytes())['output']:raise ValueError('unknown file')
    all0=read(p);dra=np.array([num(x['ramax'])-num(x['ramin'])for x in all0])
    ddec=np.array([num(x['decmax'])-num(x['decmin'])for x in all0])
    print('imprecise >.05 deg groups',sum(np.hypot(dra,ddec)>.05))
    ra0,de0=np.array([[num(x['ra0']),num(x['dec0'])]for x in all0]).T
    tree=cKDTree(vec(ra0,de0));raw=pool();ra,de,x,y=np.array([[num(r[k])for k in ['ra16','dec16','pmra','pmdec']]for r in raw]).T
    matched=[]
    for epoch in (2000.,2016.,2021.,2026.):
        A=vec(ra+(epoch-2016.)*x/3.6e6/np.cos(np.radians(de)),de+(epoch-2016.)*y/3.6e6)
        for i,inds in enumerate(tree.query_ball_point(A,700./206265.)):
            for j in inds:
                matched.append(dict(source_id=raw[i]['source_id'],i=j,epoch=epoch,sep=round(np.linalg.norm(A[i]-tree.data[j])*206265.,3),instrument=all0[j]['instrument'],n=int(all0[j]['n'])))
    fit={}
    for v in matched:
        k=v['source_id'],v['i']
        if k not in fit or fit[k]['sep']>v['sep']:fit[k]=v
    rows=sorted(fit.values(),key=lambda x:x['sep'])
    jwrite(GROUND/'sightlines.json',dict(radius_arcsec=700.,matches=rows,source=dig(p),scope=dig(U/'directions.csv.gz')))
    print('field pairs',len(rows),rows[:5])
if __name__=='__main__':evaluate()
