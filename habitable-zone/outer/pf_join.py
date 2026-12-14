"""Join exact time-stage rows against the previous program exposure index."""
from pf_times import *
CODE='25e4311c08b0f927fa25ff30c08359854027a6194bd861ae7d6cdba54f3cc30e'
def times():
    out=[]
    for r in authorize(CODE):
        f=F/'dates'/(r['id']+'.csv');a=json.loads(f.with_suffix('.json').read_bytes())
        if a['lock']!=CODE or a['extracted']!=dig(f):raise ValueError('dates')
        q=read(f)
        if len(q)!=int(r['expected'])or {z['tag']for z in q}!={r['tag']}:raise ValueError('incomplete projection')
        out.extend(q)
    return out
def rows(r,t,hist):
    tab=sorted([x for x in t if x['id']==r['id']],key=lambda q:num(q['jd']))
    prev=[z for z in hist if z['host']==r['host']]
    days=np.array([num(x['jd'])for x in prev]);v=np.array([num(x['jd'])for x in tab])
    d=abs(v[:,None]-days);ix=np.argmin(d,axis=1)
    gap=np.min(d,axis=1);grp=np.r_[0,np.cumsum(np.diff(v)>.55)]
    pri=np.array([x['inst'].startswith(r['primary'])for x in tab])
    fresh=(gap>.6)&pri
    for k in set(grp):
        if not fresh[grp==k].all():fresh[grp==k]=False
    out=[]
    for i,x in enumerate(tab):
        reason='unselected instrument'if not pri[i]else 'prior date'if gap[i]<=.6 else 'overlap group'if not fresh[i]else 'time pass'
        out.append(dict(**x,host=r['host'],group=int(grp[i]),primary=int(pri[i]),fresh=int(fresh[i]),reason=reason,nearest=round(gap[i],7),bank=prev[ix[i]]['bank']))
    return out
def main():
    if (F/'allocation.json').is_file():raise FileExistsError
    t=times();hist=read(F/'historical.csv.gz');out=[];count=[]
    for r in authorize(CODE):
        z=rows(r,t,hist);out.extend(z)
        v=[x for x in z if x['fresh']];q=np.array([num(x['jd'])for x in v]);n=len(set(x['group']for x in v))
        c=dict(id=r['id'],host=r['host'],n=len(z),primary=sum(x['primary']for x in z),fresh=len(q),nights=n,span=round(np.ptp(q),3)if len(q)else 0,inst=' '.join(sorted({x['inst']for x in v})))
        count.append(c)
        print(c['host'],c['primary'],c['fresh'],n,c['span'],c['inst'])
    write(F/'overlap.csv',out);write(F/'count.csv',count)
if __name__=='__main__':main()
