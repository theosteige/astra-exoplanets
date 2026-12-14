"""Supplementary proper-motion check of the K2 comparison fields."""
from sp_time import *
def run():
    p=Path('../k2/design/return19/sample.csv')
    if dig(p)!='9f4069db5f2a1077b38be7d6e8d22097d5a6322a884b8e01138c53d143de4b38':raise ValueError('K2 list changed')
    a=read(p);assert len(a)==40;years=[2000.,2016.,2022.,2027.]
    pts=np.vstack([np.asarray([pos(x,yr)for x in a])for yr in years]);assert np.isfinite(pts).all()
    out=[]
    for x in roster():
        if x['target_name']not in PLAN:continue
        s,i=min((float(v),j)for yr in years for j,v in enumerate(dist(pts,pos(x,yr))))
        if (s<400. or set(x['tic'].split())&{r['tid']for r in a}or x['source_id']in {r['Gaia']for r in a}):raise ValueError('K2 conflict')
        out.append(dict(target=x['target_name'],EPIC=a[i%len(a)]['epic'],separation=round(s,3)))
    f=SP/'return19.csv';write(f,out)
    jwrite(f.with_suffix('.json'),dict(utc=now(),rows=len(a),source=dig(p),result=dig(f)))
    print('K2 guard',min(x['separation']for x in out))
if __name__=='__main__':run()
