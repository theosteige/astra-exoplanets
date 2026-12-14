"""Archive capabilities. Count KPF metadata without individual observation dates or files."""
from kp_schema import *
def run():
    for tag,q in [('classes','SELECT datlevel,koaimtyp,propint,count(*) as n FROM koa_kpf GROUP BY datlevel,koaimtyp,propint')]:
        p=P/(tag+'.csv')
        if p.exists():continue
        m,r=query(q)
        if r:write(p,r);m['extracted']=dig(p);print('classes',len(r),r[:2],flush=True)
        jwrite(p.with_suffix('.json'),m)
if __name__=='__main__':run()
