"""Aggregate only date counts in three approximate precision regimes for guarded candidate labels."""
from co_counts import *
from co_match import pre
from datetime import date
def run():
    a=pre();u=sorted(r['target_name']for r in a)
    assert len(u)==226 and all(re.fullmatch(r'[A-Za-z0-9_ .+-]+',s)for s in u)
    names='('+','.join("'"+s+"'"for s in u)+')'
    b,c=[(day-date(1858,11,17)).days for day in (date(2007,6,1),date(2014,11,1))]
    sets=[('98',f't_min<{b}'),('07',f't_min>={b} and t_min<{c}'),('14',f't_min>={c}')]
    for era,span in sets:
        q="SELECT target_name,count(*) as n,count(distinct floor(t_min-0.5)) as nights FROM ivoa.ObsCore WHERE "+SEL+" and "+span+" and target_name in "+names+" GROUP BY target_name"
        z=derived('era'+era,q)
        print(era,len(z),sum(int(x['n'])for x in z),flush=True)
        if not z or any(x['target_name']not in u for x in z):break
        time.sleep(1.8)
if __name__=='__main__':run()
