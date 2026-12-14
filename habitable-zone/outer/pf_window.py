"""Estimate phase information from times and known ephemerides only."""
from pf_join import *
from nv_roster import K
def controller(r):
    return [z for z in read(F/'controls.csv')if z['tic_id']==r['tic']]
def window(q,r,p):
    t=np.array([num(z['jd'])for z in q]);dt=t-t[0]
    inst=np.array([z['inst']for z in q]);group=np.array([int(z['group'])for z in q])
    w=1./np.bincount(group)[group];sq=np.sqrt(w[:,None])
    col=[(inst==v)*1. for v in np.unique(inst)]+[dt/np.ptp(dt)]
    for z in controller(r):
        a=2.*np.pi*dt/num(z['pl_orbper']);col.extend([np.sin(a),np.cos(a)])
    basis=np.array(col).T*sq
    Q=np.linalg.qr(basis,mode='reduced')[0]
    ph=dt[:,None]/p
    u=np.sin(2.*np.pi*ph)*sq;v=np.cos(2.*np.pi*ph)*sq
    u-=Q@(Q.T@u);v-=Q@(Q.T@v)
    a,b,c=[np.sum(x,axis=0)for x in (u*u,v*v,u*v)]
    low=(a+b-np.sqrt((a-b)**2+4.*c*c))/sum(w)
    phases=np.sort(ph%1.,axis=0)
    gap=np.max(np.diff(np.vstack([phases,phases[0]+1.]),axis=0),axis=0)
    return dict(n=len(q),night=len(set(group)),span=np.ptp(dt),eff=low,gap=gap)
def metric(q,r,p,held):
    d,h=(window([x for x in q if (int(x['group'])in held)==role],r,p)for role in [False,True])
    valid=(d['gap']<=.35)&(h['gap']<=.37)&(d['eff']>=.23)&(h['eff']>=.18)&(d['span']>=2.*p)&(h['span']>=p)
    info=np.minimum(d['eff']*d['night'],h['eff']*h['night'])
    inv=np.sqrt(np.maximum(info,0.))
    score=valid.mean()+.015*np.mean(inv)-.06*np.mean(np.maximum(d['gap'],h['gap']))
    return score,valid,d,h
def splits(q,r):
    n=sorted({int(z['group'])for z in q});N=len(n)
    if N<40:return
    for j in range(max(25,round(.56*N)),min(N-15,round(.70*N))+1):
        yield 'chronological',set(n[j:])
    if r['id']=='p00':return
    # Separated blocks provide usable baseline on very sparse seasons.
    j=round(.36*N);b=j//2;c=j-b
    for start in range(0,N-b-c,2):
        for end in range(start+b+2,N-c+1,2):
            yield 'two blocks',set(n[start:start+b]+n[end:end+c])
def choose(q,r):
    p=np.geomspace(num(r['pin']),num(r['pout']),151)
    opts=[]
    for label,g in splits(q,r):
        score,ok,d,h=metric(q,r,p,g)
        opts.append((score+.03*(label=='chronological'),label,g))
    if not opts:return None
    _,label,g=max(opts,key=lambda t:t[0]);return label,g,len(opts)
def run():
    if(F/'allocation.json').exists():raise FileExistsError
    a=read(F/'overlap.csv');summary=[];parts=[];points=[]
    for r in read(F/'hosts.csv'):
        rows=[x for x in a if x['id']==r['id']]
        q=[x for x in rows if x['fresh']=='1']
        best=choose(q,r)
        if best is None:continue
        label,g,n=best;p=np.geomspace(num(r['pin']),num(r['pout']),1401)
        _,good,d,h=metric(q,r,p,g)
        N=len({z['group']for z in rows})
        k=K(10.,p,num(r['mass']))
        # Approximate scales from the errors *in the full multi-instrument publication*.
        xd,xh=(k/num(r['ctrl_error'])*np.sqrt(np.maximum(z['eff'],0.)*z['night']/N)for z in (d,h))
        z=good*np.minimum(xd/5.,xh/3.)
        idx=int(np.argmax(z))
        record=dict(id=r['id'],host=r['host'],method=label,choices=n,nd=d['n'],nh=h['n'],ndays=d['night'],hdays=h['night'],dspan=d['span'],hspan=h['span'],
            fraction=good.mean(),best_period=p[idx]if good.any()else '',proxy_d=xd[idx]if good.any()else 0.,proxy_h=xh[idx]if good.any()else 0.,proxy_both=z[idx])
        print(r['host'],label,n,d['night'],h['night'],round(good.mean(),3),'best z10',round(record['proxy_d'],2),round(record['proxy_h'],2),flush=True)
        summary.append(record)
        for x in q:parts.append(dict(id=x['id'],recno=x['recno'],group=x['group'],proposal='reserve'if int(x['group'])in g else 'discovery'))
        for j,v in enumerate(p):points.append(dict(id=r['id'],p=v,valid=int(good[j]),d_gap=d['gap'][j],h_gap=h['gap'][j],d_eff=d['eff'][j],h_eff=h['eff'][j],z10_d=xd[j],z10_h=xh[j]))
    write(F/'geometry.csv',summary);write(F/'proposals.csv',parts);write(F/'phase.csv.gz',points)
if __name__=='__main__':run()
