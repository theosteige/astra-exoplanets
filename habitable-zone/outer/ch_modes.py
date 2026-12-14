"""Local timing and depth inference for the two low-S/N TESS clocks. Does not assign a global FAP.
This is a discovery fit and explicitly allows alias uncertainty outside each local mode.
"""
import math,json
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.special import softmax,logsumexp
from scipy.stats import qmc
from ch_clocks import C,star,write,tess_curve,put,encode
from common import mad,flux_at
M=C/'modes'
TARGETS={406941612:37.58385416666667,178351350:86.50252525252526}
def selected(t):
    a=json.loads((C/'dense'/(str(t)+'.json')).read_bytes())['rows']
    return next(r for r in a if r['sign']==1 and abs(r['p']-TARGETS[t])<1.e-6)
def visit(z,g,obs,extent=2.20,order=1):
    n=obs['n'];d=g['hours']/24.;epoch=g['epoch']+n*g['p']
    t,y,cad,w=z
    ok=abs(t-epoch)<extent*d
    t=t[ok];y=y[ok];y=y-np.median(y)
    dt=max(cad,d/22.)
    ix=np.floor((t-epoch+extent*d)/dt).astype(int)
    count=np.bincount(ix);q=count>0
    x=np.bincount(ix,t-epoch)[q]/count[q];b=np.bincount(ix,y)[q]/count[q]
    sigma=max(w,mad(np.diff(y))/np.sqrt(2.))
    noise=sigma/np.sqrt(count[q])
    D=np.column_stack([(x/d)**j for j in range(order+1)])
    dx=np.sqrt(3.)*abs(x[None,:]-x[:,None])/d
    bases=[]
    err=sigma/np.sqrt(d/cad)
    for a,tau in [(0.,1.),(.8,.15),(.8,.80),(2.,.22),(2.,1.1),(6.,.35),(6.,1.4)]:
        z=dx/tau
        K=(err*a)**2*(1.+z)*np.exp(-z)+np.diag(noise**2)
        L=cho_factor(K);V=cho_solve(L,np.eye(len(b)));H=D.T@V@D
        Q=V-V@D@np.linalg.solve(H,D.T@V)
        l=-.5*(b@Q@b+2*np.log(np.diag(L[0])).sum()+np.linalg.slogdet(H)[1])
        bases.append((Q,Q@b,l))
    return n,x,bases,dt
def intervals(x,w):
    ids=np.argsort(x);v=np.cumsum(w[ids])
    return np.interp([.025,.16,.50,.84,.975],v,x[ids]).tolist()
def fit(t,mode,power):
    g=selected(t);h=star(t)
    exact=mode=='main'
    seq=tess_curve(t,raw=mode=='sap')
    obs=json.loads(g['details'])
    windows=[visit(seq[x['sec']],g,x,extent=3.1 if mode=='wide'else 2.2,order=2 if mode=='wide'else 1)for x in obs]
    nlast=max(x['n']for x in obs)
    s=qmc.Sobol(d=5,scramble=True,seed=t).random_base2(power)
    d=g['hours']/24.;offset=(s[:,:2]-.5)*.76*d;dp=(offset[:,1]-offset[:,0])/nlast
    p=g['p']+dp;e=g['epoch']+offset[:,0]
    duration=d*(.56+s[:,2]*.97)
    ingress=.047+.285*s[:,3];depth=g['depthgp']*(.04+2.12*s[:,4]);x=np.c_[offset[:,0],dp,duration,ingress,depth]
    likes=[]
    for n,tm,bases,bw in windows:
        ll=[]
        for j in range(0,len(x),1536):
            start,period,width,frac,dep=[w[:,None]for w in x[j:j+1536].T]
            u=tm[None,:]-start-n*period
            model=dep*sum(np.clip((width*.5-abs(u+q))/(width*frac),0.,1.)for q in (-bw/3,0,bw/3))/3.
            ans=np.array([l0-model@v-.5*np.sum((model@Q)*model,axis=1) for Q,v,l0 in bases])
            ll.append(logsumexp(ans,axis=0)-logsumexp([l0 for Q,v,l0 in bases]))
        likes.append(np.concatenate(ll))
    ls=np.array(likes);tot=ls.sum(axis=0);w=softmax(tot);i=int(np.argmax(tot))
    fields=dict(epoch_bjd=e+2457000.,period_d=p,duration_h=duration*24.,ingress=ingress,depth_ppm=depth,radius_rearth=h.rad*109.08*np.sqrt(depth/1.e6),earth_flux=flux_at(p,h.rad,h.mass,h.teff))
    stats=dict(tic=t,mode=mode,draws=len(s),map_score=float(np.sqrt(max(0.,2*tot[i]))),llmax=float(tot[i]),by_sector={str(a['sec']):float(b)for a,b in zip(obs,ls[:,i])},
        local_evidence=float(logsumexp(tot)-np.log(len(tot))),ess=float(1./(w@w)),cov_tp=np.cov(np.vstack([e,p]),aweights=w).tolist(),
        quantiles={k:intervals(y,w)for k,y in fields.items()},maximum={k:float(y[i]) for k,y in fields.items()})
    ids=np.searchsorted(np.cumsum(w),(np.arange(4096)+.5)/4096.)
    samples=np.column_stack([y[ids]for y in fields.values()])
    return stats,samples
def run():
    if (C/'rv/freeze.json').exists():raise RuntimeError('frozen')
    for t in TARGETS:
        for mode,power in [('main',17),('wide',15),('sap',15)]:
            stats,x=fit(t,mode,power);put(M/f'{t}_{mode}.json',encode(stats))
            print(t,mode,'z',round(stats['map_score'],3),'ll',round(stats['local_evidence'],2),'sector_ll',list(np.round(list(stats['by_sector'].values()),2)),'ESS',round(stats['ess']),'median',np.round(np.median(x,axis=0),6),flush=True)
            if mode=='main':
                np.savetxt(M/f'{t}_samples.csv',x,delimiter=',',fmt='%.12f',header=','.join(stats['quantiles']),comments='')
                first=math.floor((2447000.-np.median(x[:,0]))/np.median(x[:,1]))
                last=math.ceil((2462200.-np.median(x[:,0]))/np.median(x[:,1]))
                rows=[]
                for n in range(first,last+1):
                    q=np.percentile(x[:,0]+n*x[:,1],[2.5,16.,50.,84.,97.5])
                    rows.append([n,*q])
                np.savetxt(M/f'{t}_epochs.csv',np.array(rows),delimiter=',',fmt=['%d']+['%.9f']*5,header='cycle,BJD_TDB_lo95,lo68,median,hi68,hi95',comments='')
if __name__=='__main__':run()
