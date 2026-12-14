"""Align only verified observation identities, without loading any new measurements."""
from qr_epoch import *
CODE='a7b0f9925f4698e37ecf3654e20f6a06b577cd430063c7bcdf32d9327a968fcf'
def epoch_rows():
    rows=[]
    for r in authorized(CODE):
        f=Q/'dates'/('q04_fulljd.csv' if r['id']=='q04' else r['id']+'.csv')
        m=json.loads(f.with_suffix('.json').read_bytes())
        if 'failure'in m:continue
        if m['lock']!=CODE or dig(f)!=m['extracted']:raise ValueError(r['id'])
        for a in read(f):rows.append(dict(**a,host=r['host'],tic=r['tic']))
    return rows
def groupcount(t):
    if len(t)==0:return 0
    return int(1+np.sum(np.diff(np.sort(t))>.55))
def run():
    if (Q/'allocation.json').exists():raise FileExistsError
    old=read(Q/'historical.csv.gz');data=epoch_rows()
    rows=[];over=[]
    for r in authorized(CODE):
        k=r['host'];tag=r['id']
        prev=[x for x in old if x['host']==k]
        t0=np.array([num(x['bjd_proxy'])for x in prev])
        for ins in sorted({z['instrument']for z in data if z['id']==tag}):
            z=[q for q in data if q['id']==tag and q['instrument']==ins]
            t=np.array([num(x['time_jd'])for x in z])
            ids=np.argmin(abs(t[:,None]-t0),axis=1)if len(t0)else np.zeros(len(t),int)
            dt=abs(t-t0[ids])if len(t0)else np.full(len(t),np.inf)
            seq=np.argsort(t);new=dt>.6
            for g in np.split(seq,np.flatnonzero(np.diff(t[seq])>.55)+1):
                if not new[g].all():new[g]=False
            if tag=='q09':new[:]=False
            for i,x in enumerate(z):
                earlier=prev[ids[i]]if prev else None
                over.append(dict(**x,closest_prior=earlier['source']if earlier else '',prior_instrument=earlier['instrument']if earlier else '',
                                nearest_days=round(dt[i],7)if earlier else '',fresh=int(new[i]),reason='repeat reduction'if tag=='q09'else 'prior night'if not new[i]else 'time-only pass'))
            out=dict(host=k,id=tag,inst=ins,records=len(t),nights=groupcount(t),min_match=int(sum(dt<=.002)),fresh=int(sum(new)),
                     n=groupcount(t[new]),span=round(np.ptp(t[new]),3)if new.any()else 0.)
            rows.append(out)
            print(k,ins,tag,len(t),out['min_match'],'fresh',out['fresh'],'nights',out['n'],'span',out['span'])
    write(Q/'counts.csv',rows);write(Q/'join.csv',over)
if __name__=='__main__':run()
