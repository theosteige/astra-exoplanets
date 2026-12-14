"""Second preflight excludes all measured C16 stars in pool and around it."""
import sys
sys.path.insert(0,'.')
from repeat079_select import *
P=Path('tmp/phot079')
q=table(P/'member.csv');late=table(P/'late.csv')
h=late[late.reasons.map(lambda reasons:any(x.split('_')[0]!='18'for x in reasons.split('|')))]
a=q[q.epic.isin(h.epic)]
assert set(a.epic)=={'211693763','211718187'}
q['prior_other_d']=compare(rows(q),rows(h))[0]
q['late_clear']=q.prior_other_d>405.
emit(P/'additional.csv',q)
b=q[q.late_clear]
emit(P/'unexposed.csv',b)
print('Initial',len(q),'later',len(b),'matched',sum(abs(b.Kp.astype(float)-16.736)<=.50),'confirmed',set(b.epic)&{'212069861','212088059'})
d=(P/'guard.py').read_text().replace("RUN/'member.csv'","RUN/'unexposed.csv'")
(P/'eligibility.py').write_text(d)
