"""Signed recovery in discovery light curves only. No data beyond sector 55.

Post-TGLC injections measure our search, not upstream pipeline attenuation.
Mode 0 leaves every phase random. Mode 1 requires observing opportunities
on at least three cycles in two sectors, using timestamps only.
"""
import time,sys
import numpy as np,pandas as pd
import frontier_discovery as fd, frontier_review as fr
from concurrent.futures import ThreadPoolExecutor
import mixed_search as ms
from mixed_review import shape
SIGNAL=[1.,1.6,2.4,3.6]
def design(row,data,mode):
    rng=np.random.default_rng([104155,mode,int(row.order)])
    for k in range(1,1+(1 if mode==0 else 40)):
        P=np.exp(rng.uniform(np.log(row.prv),np.log(row.pem)))
        T=1300.+rng.uniform()*P
        b=rng.uniform(0.,.90)
        D=row.td/24*(P/row.prg)**(1/3)*np.sqrt(1-b*b)
        captured=[]
        for h,t,p,s,n in data:
            if len(t)<220:continue
            center=np.rint((t-T)/P)
            phase=t-T-P*center
            w=np.abs(phase)<.5*D
            for j in np.unique(center[w]):
                m=w&(center==j)
                if np.sum(n[m])>=.56*86400*D and m.sum()>=2:
                    captured.append((int(h['SECTOR']),T+j*P))
        ns=len(set(x[0]for x in captured))
        if not mode or (ns>=2 and len(captured)>=3):break
    return dict(mode=mode,trial=k,P=P,T=T,D=D,b=b,ne=len(captured),ns=ns),np.array([x[1]for x in captured])
def match(t,par,centers,sign):
    ok=t[(t.sign==sign)&(t.kind=='multi')].sort_values('score',ascending=False)
    if len(ok)==0:return {}
    out=dict(top_score=ok.iloc[0].score,top_period=ok.iloc[0].P)
    P,T,D=(par[k] for k in ['P','T','D'])
    for row in ok.itertuples():
        support=abs(ms.delta(centers,row.P,row.T))<.5*D
        if len(centers) and np.all(support) and abs(row.P/P-1.)<.005:
            out.update(found=1,score=row.score,z=row.z,rank=row.rank,estimate=row.P,depth=row.depth,rp=row.rp)
            break
    return out

def apply(row,vis,modes=(0,1)):
    data,meta=fd.load(row.source_id,vis)
    row=row._replace(tic=meta['tic'][0]if len(meta['tic'])==1 else 0)
    assert row.tier!='check' and all(m['SECTOR']<=55 for m,*_ in data)
    out=[]
    for mode in modes:
        par,centers=design(row,data,mode)
        y=[]
        for m,t,p,s,n in data:
            sm=shape(ms.delta(t,par['P'],par['T'])/par['D'],np.maximum(n,1)/86400/par['D'],.13)
            y.append((m,t,p,s,n,sm))
        for rad in SIGNAL:
          depth=(rad/109.076/row.rad)**2
          for sign in [1,-1]:
            o={**par,'radius':rad,'sign':sign,'injected_ppm':depth*1e6,'order':row.order,
               'tier':row.tier,'source_id':row.source_id,'tic':row.tic,'tmag':row.tmag,'found':0,'reviewed':0,
               'good':len(data),'attempted':len(vis),'receipt':meta['npz']}
            if par['ne']>=3 and (not mode or par['ns']>=2):
                d=[(m,t,p-np.median(p)*sign*depth*sm,s-np.median(s)*sign*depth*sm,n)for m,t,p,s,n,sm in y]
                a=ms.discover(row,d,nmax=12,nsmax=58)
                if len(a):
                    result=match(a,par,centers,sign)
                    o.update(result)
                    if o['found']:
                        q=a.assign(order=row.order,source_id=row.source_id)
                        for k in 'prv pem prg td mass rad tier'.split():q[k]=getattr(row,k)
                        h=fr.shortlist(q)
                        h=h[(h.sign==sign)&(h['rank']==o['rank'])]
                        if len(h):
                            v=fr.rate(pd.DataFrame(fr.all_diagnostics(h,d))).iloc[0]
                            o['reviewed']=1
                            for k in 'merit coh p_z s_z q_z extra_z leading loso r_cons'.split():o[k]=v[k]
            out.append(o)
    return out
def run(lo,hi,count,n):
    stars,vis,spent=fd.verify()
    ms.kernel()
    rng=np.random.default_rng([2137837,lo,hi])
    pool=stars[stars.order.between(lo,hi)]
    sample=pool.iloc[rng.choice(len(pool),size=count,replace=False)]
    start=time.monotonic()
    print('start',fd.utc(),lo,hi,count,n,flush=True)
    rows=[]
    def process(r):return apply(r,vis[r.source_id])
    with ThreadPoolExecutor(n)as p:
        for i,f in enumerate(p.map(process,sample.itertuples(index=False)),1):
            rows.extend(f)
            if i%25==0:print(i,len(rows),round(time.monotonic()-start,1),flush=True)
    tab=pd.DataFrame(rows)
    dest=fd.W/'review'/f'injections_{lo}_{hi}_{count}.csv.gz'
    tab.to_csv(dest,index=False,compression={'method':'gzip','mtime':0})
    print(fd.hashf(dest),fd.utc())
    print(tab.assign(geometric=(tab['ne']>=3)&(tab['ns']>=2),strong=tab.get('merit',0)>=6).groupby(['mode','radius','sign'])[['geometric','found','reviewed','strong']].sum())
if __name__=='__main__':run(*map(int,sys.argv[1:]))

