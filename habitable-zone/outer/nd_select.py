"""Exact pre-fire discovery allocation. No velocity, uncertainty or activity fields."""
from nd_power import *
STARS=[BA,LA];ACTIVE=[BA,LA,NE]
CAL=PLAN/'schedule.csv.gz'
def desired():
    d=load();old=hist(d);nd,vis,b,c=inspect(d,old)
    rows=[]
    for x in nd+vis:
        s=x['star'];n=int(x['night']);fac=x['inst'];reason=x['reject']
        if s==SF:reason='keep closed '+reason
        role='X'
        if not reason:
            if fac=='V' or n<59740:role='D'
            elif n>=59801 and s in STARS:role='R'
            else:reason='boundary'
        rows.append(dict(star=s,inst=fac,id=x['id'],label=x['label'],jd=x['jd'],night=x['night'],role=role,guard=reason.strip(),old=x['gap'],shared=x.get('shared','')))
    a,b=([q for q in rows if q['role']==label]for label in ['D','R'])
    for fac in ['V','N']:
        aa=[x for x in a if x['inst']==fac]
        if len({x['id']for x in aa})!=len(aa):raise ValueError('duplicate')
    if not all(min(abs(x['jd']-y['jd'])for x in a)>1.02 for y in b):raise ValueError('cross-star reserve')
    if any(s['star']==SF for s in a+b):raise ValueError('GJ3378')
    if min(y['old']for y in b)<=1.02:raise ValueError('prior dates')
    for s in STARS:
        night,t=sample(s)['N']
        if {v['night']for v in a if v['star']==s and v['inst']=='N'}!=set(night[night<59799]):raise ValueError('early')
        if {v['night']for v in b if v['star']==s}!=set(night[night>=59801]):raise ValueError('late')
    if Counter((x['star'],x['inst'])for x in a)!={(BA,'N'):35,(LA,'N'):71,(NE,'N'):28,(BA,'V'):373,(LA,'V'):276,(NE,'V'):43}:raise ValueError('D counts')
    if Counter(x['star']for x in b)!={BA:68,LA:70}:raise ValueError('R counts')
    return rows
def make():
    rows=desired();save(CAL.name,rows)
    print(Counter((s['star'],s['inst'],s['role'])for s in rows))
    print('gap',min(abs(x['jd']-y['jd'])for x in rows if x['role']=='D'for y in rows if y['role']=='R'))
if __name__=='__main__':make()
