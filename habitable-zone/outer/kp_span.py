"""Check whether aggregate KOA labels mix sky pointings. No individual observation rows."""
from kp_windows import *
def run():
    q=read(P/'nights.csv');names=[x['targname']for x in q if int(x['nights'])>=29]
    assert all(re.fullmatch(r'[a-zA-Z0-9_+ .-]+',k)for k in names)
    p=P/'bounds.csv'
    if p.exists():return
    z=','.join("'"+s+"'"for s in names)
    req="SELECT targname,count(*) as n,min(ra) as rlo,max(ra) as rhi,min(dec) as dlo,max(dec) as dhi FROM koa_kpf WHERE "+COND+" and targname in ("+z+") GROUP BY targname"
    m,a=query(req,60)
    if not a:return
    if not {x['targname']for x in a}==set(names):raise ValueError('mismatch')
    write(p,a);jwrite(p.with_suffix('.json'),dict(m,extracted=dig(p)))
    print('aggregate bounds',len(a))
if __name__=='__main__':run()
