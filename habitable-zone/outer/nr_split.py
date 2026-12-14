"""Globally disjoint date allocation using release timing and membership only."""
from nr_join import *
RESERVED=(0,1,8,10,11,18,19,23,24,28)
def roles():
    out,audit=protected();days=np.unique([q['night']for q in out if q['archive']=='ESO'])
    pieces=np.split(days,1+np.flatnonzero(np.diff(days)>=6))
    if len(pieces)!=29 or len(days)!=182:raise ValueError('calendar')
    mapping={int(n):i for i,x in enumerate(pieces)for n in x}
    views=[];labels=[]
    for v in out:
        if v['archive']=='CADC':
            views.append(dict(v,block='',arm='S'));continue
        b=mapping[v['night']];arm='R'if b in RESERVED else'D'
        if v['role']!='consider'or v['reason']:arm='X'
        views.append(dict(v,block=b,arm=arm))
    for i,x in enumerate(pieces):
        r=[z for z in views if z['block']==i]
        labels.append(dict(block=i,start=int(x[0]),end=int(x[-1]),nights=len(x),products=len(r),role='R'if i in RESERVED else'D',**{star:len({v['night']for v in r if v['star']==star})for star in LIST}))
    cad=[v for v in views if v['archive']=='CADC']
    if len(cad)!=275 or any(v['arm']!='S'for v in cad):raise ValueError('SPIRou embargo')
    dp=[v for v in views if v['archive']=='ESO']
    if len(dp)!=868 or len(set(z['uid']for z in dp))!=868:raise ValueError('unexpected roster')
    d=set(q['night']for q in views if q['arm']=='D');r=set(q['night']for q in views if q['arm']=='R')
    if d&r or min(abs(j-k)for j in d for k in r)<6:raise ValueError('cross-contamination')
    # Verify whole facilities use the same assignment at these target times.
    if any(q['night']!=q['chile']for q in dp):raise ValueError('night definition')
    return views,labels
def configurations(records):
    tot=[]
    for name in LIST:
        z=[x for x in records if x['star']==name and x['archive']=='ESO'];nights=np.unique([q['night']for q in z]);k=np.argmax(np.diff(nights))+1
        a,b=nights[:k],nights[k:]
        for arm in ['D','R']:
            rows=[q for q in z if q['arm']==arm]
            dd=np.array([q['night']for q in rows]);unique=set(dd)
            c=dict(star=name,arm=arm,products=len(rows),nights=len(unique),first=len(unique&set(a)),second=len(unique&set(b)),season_gap=b[0]-a[-1],span=np.ptp(dd),segments=len(set(q['block']for q in rows)))
            for k in ('NIRPS','HARPS'):
                it=[r for r in rows if r['instrument']==k]
                c[k]=len(it);c[k+'_nights']=len(set(q['night']for q in it))
            if c['first']==0 or c['second']==0 or c['nights']<(30 if arm=='D'else 12):raise ValueError('support')
            tot.append(c)
    return tot
def run():
    if (N/'allocation.json').is_file():raise FileExistsError('frozen')
    records,labels=roles();s=configurations(records)
    write(N/'allocation.csv.gz',records);write(N/'groups.csv',labels);write(N/'counts.csv',s)
    for arm in ('D','R','S','X'):
        z=[q for q in records if q['arm']==arm];print(arm,len(z),len(set(q['night']for q in z)))
    print([(q['star'],q['arm'],q['nights'],q['first'],q['second'])for q in s])
if __name__=='__main__':run()
