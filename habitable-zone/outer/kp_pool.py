"""Aggregate counts only, with an extra month of age beyond each nominal public interval."""
from kp_schema import *
def run():
    cond="koaimtyp='object' and datlevel=0 and ra is not null and dec is not null and exptime>=30 and ((propint=18 and mjd_obs<60808) or (propint=12 and mjd_obs<60992) or (propint=6 and mjd_obs<61172) or (propint=0 and mjd_obs<61355))"
    p=P/'counts.csv'
    if p.exists():return
    q="SELECT targname,count(*) as n,avg(ra) as mean_ra,avg(dec) as mean_de FROM koa_kpf WHERE "+cond+" GROUP BY targname HAVING count(*)>=15"
    m,r=query(q)
    if r:
        write(p,r);m['extracted']=dig(p)
        print('names',len(r),'total',sum(int(x['n'])for x in r),'max',max(int(x['n'])for x in r))
    jwrite(p.with_suffix('.json'),m)
if __name__=='__main__':run()
