"""Discovery only. Refine signed integer-strip seeds at four-minute resolution.

No window in the reserved half is opened. Revisit every peak with all usable
centers near the trial ephemeris, including observed transits with zero or
opposite signal. Output is a screening statistic, not a significance test.
"""
from __future__ import annotations
import sys,io,json,time
from functools import lru_cache
import numpy as np,pandas as pd
import period_batch as batch, period_grid as pg, coherent_plan as cp, whiten as wh, recovery
from coherent_plan import D,W,ROOT,H,js,freeze
DT=pg.DT
MAXW=1.65
CLIP=4.8
def signature():
    return dict(coarse=batch.sign(),refine=H(ROOT/'src/period_refine.py'))
def input_grid(A):
    tick=np.rint(A[:,0]/DT).astype('i8')
    start=tick.min()-1
    idx=tick-start
    assert np.max(abs(tick*DT-A[:,0]))<1e-6 and len(np.unique(tick))==len(tick)
    scale=np.median(A[:,2])
    grid=np.zeros((idx.max()+2,3))
    grid[idx,0]=A[:,1]
    grid[idx,1]=np.minimum(A[:,2]/scale,MAXW)
    grid[idx,2]=A[:,4]
    return start,grid,scale

def windows(parts,p,b,y):
    # Include cycles just beyond either edge in case of a sub-duration shift.
    n=int(max(np.ceil((s['t'][-1]-s['t'][0]+4*y)/p.min())for s in parts))+1
    delta=np.arange(n,dtype='i4')[None,:]
    chunks=[]
    for s in parts:
        lo,hi=s['t'][0]-2*y,s['t'][-1]+2*y
        k=(np.ceil((lo-b)/p).astype('i4'))[:,None]+delta
        mask=b[:,None]+k*p[:,None]<=hi
        chunks.append(np.where(mask,k,-99999))
    k=np.concatenate(chunks,axis=1)
    k.sort(axis=1)
    k=k[:,(k>-99999).any(axis=0)]
    if not k.size:return k
    # One cycle near a sector boundary must never recur twice.
    k[:,1:]=np.where(k[:,1:]==k[:,:-1],-99999,k[:,1:])
    return k

@lru_cache(None)
def shifts():
    # Phases of first and last transit are more nearly independent than
    # period and epoch. An epoch in the middle of the time span decouples them.
    a=np.array([0.,-.12,.12,-.24,.24,-.42,.42])
    x,y=np.meshgrid(a,a,indexing='ij')
    return ((x+y)/2).ravel(),(y-x).ravel()

def summarize(Z,U,sign):
    # Last axis counts individual transits. Gather the strongest contributor
    # and leave it out, then find the least favorable single-event omission.
    z=sign[...,None]*Z
    w=U**2
    n=np.sum(U>0,axis=-1)
    sw=w.sum(axis=-1)
    unit=1/np.sqrt(np.maximum(1e-12,sw))
    num=(np.clip(z,-CLIP,CLIP)*U)
    total=num.sum(axis=-1)
    score=total*unit
    raw=(z*U).sum(axis=-1)*unit
    loo=np.min(np.where(U>0,(total[...,None]-num)/np.sqrt(np.maximum(sw[...,None]-w,1e-12)),1e6),axis=-1)
    neff=sw**2/np.maximum(1e-20,(w*w).sum(axis=-1))
    chi=np.maximum(0,(z*z).sum(axis=-1)-raw**2)/np.maximum(n-1,1)
    # Mild robust penalty on excess point-to-point variability. The raw,
    # clipped, leave-one-out and scatter diagnostics stay separate.
    merit=.72*score+.28*np.minimum(loo,score)-.25*np.maximum(0.,np.sqrt(chi)-1.15)
    return np.where((n>=3)&(neff>=2.05),merit,-1e9),score,raw,loo,chi,neff,n,sw

def refine_width(r,parts,seeds,d,span):
    A=wh.matched(parts,d)
    start,grid,scale=input_grid(A)
    x,y=shifts()
    width=d*DT
    lo,hi=pg.intervals(r,r.check)
    rows=[]
    for j in range(0,len(seeds),32):
        v=seeds[j:j+32]
        a,p,b=v[:,0],v[:,1],v[:,2]
        k=windows(parts,p,b,width)
        if k.shape[1]<3:continue
        P=p[:,None]*(1+width/span*y)
        B=b[:,None]+width*x
        index=np.rint((B[...,None]+k[:,None,:]*P[...,None])/DT).astype('i8')-start
        z,w,s=grid[index.clip(0,len(grid)-1)].transpose(3,0,1,2)
        info=summarize(z,w,a[:,None])
        merits=info[0].copy()
        merits[(P<lo)|(P>hi)]=-1e9
        g=merits.argmax(axis=1)
        for t,h in enumerate(g):
            if merits[t,h]<-1e8:continue
            m,sc,raw,loo,chi,neff,n,sw=[v0[t,h]for v0 in info]
            used=w[t,h]>0
            sec=s[t,h,used].astype(int)
            assert len(np.unique(k[t,used]))==n
            zi=z[t,h,used]*a[t];wi=w[t,h,used]
            idx=np.argmax(np.clip(zi,-CLIP,CLIP)*wi)
            # Report the worst leave-sector-out score when defined.
            ids,inv=np.unique(sec,return_inverse=True)
            num=np.bincount(inv,wi*np.clip(zi,-CLIP,CLIP))
            den=np.bincount(inv,wi*wi)
            remaining=(num.sum()-num)/np.sqrt(np.maximum(1e-12,sw-den))
            dep=raw/np.sqrt(sw)/scale
            rp=np.sqrt(max(dep,0.)*1e-6)*r.rad*109.076
            rows.append((int(a[t]),P[t,h],B[t,h],width,m,sc,raw,loo,chi,neff,int(n),len(ids),
                         remaining.min() if len(ids)>1 else 0.,dep,rp,zi[idx],wi[idx]**2/sw,
                         zi.min(),(zi>0).mean(),(zi>2).sum(),v[t,4],v[t,1],v[t,2],len(ids[num>0])))
    return rows
KEYS='sign P T D score z raw loo scatter neff n nsec dropsec depth rp strongest frac worst positive above2 coarse orig_P orig_T possec'.split()

def distinct(x,span,cap=80):
    if not len(x):return x
    x=x.sort_values('score',ascending=False,kind='stable')
    p,b,d=x[['P','T','D']].to_numpy().T
    skip=np.zeros(len(x),bool);keep=[]
    for i in range(len(x)):
        if skip[i]:continue
        keep.append(i)
        if len(keep)>=cap:break
        tol=np.maximum(d,d[i])
        skip|=(np.abs(wh.delta(b,p,b[i]))<.50*tol)&(abs(p-p[i])*span/p[i]<1.05*tol)
    return x.iloc[keep]

def measure(r,data,seeds,inject=None):
    parts=pg.prepare(r,data,inject)
    if not len(seeds)or not len(parts):return pd.DataFrame(columns=KEYS)
    span=max(s['t'][-1]for s in parts)-min(s['t'][0]for s in parts)
    rows=[]
    for d in np.unique(seeds[:,3]).astype(int):
        rows.extend(refine_width(r,parts,seeds[seeds[:,3]==d],d,span))
    table=pd.DataFrame(rows,columns=KEYS)
    return pd.concat([distinct(table[table.sign==s],span)for s in [1,-1]],ignore_index=True)

def output(mode,path):return W/('fine_'+mode)/path.name
def unpack(path):
    with np.load(path)as z:
        return json.loads(z['meta'].tobytes()),pd.DataFrame(z['v'],columns=KEYS)
def run(mode,a=0,b=1001):
    sig=signature()
    for ix,(r,data,inj,truth)in enumerate(batch.schedules(mode)):
        if ix<a or ix>=b:continue
        inp=batch.product(mode,r.tic,truth[3]if truth else 1)
        if not inp.is_file():continue
        out=output(mode,inp)
        binding=dict(**sig,peaks=H(inp),tic=r.tic)
        if out.exists():
            assert unpack(out)[0]['binding']==binding
            continue
        t0=time.perf_counter()
        meta,v=batch.check(inp,sig['coarse'],r)
        if data is None:data=cp.read(r)
        if mode=='invert':data=batch.invert(data)
        x=measure(r,data,v,inj)
        note={'binding':binding}
        if truth:
            p,t,d,s,rp=truth
            matched=recovery.evaluate(x,p,t,d,s,recovery.epochs(data,p,t,d))
            note['coarse']=meta['diagnostic']
            note['check']={k:(float(val) if np.isfinite(val)else None)for k,val in matched.items()}
        buf=io.BytesIO()
        np.savez_compressed(buf,v=x.to_numpy(dtype='float64'),meta=np.frombuffer(js(note),'u1'))
        freeze(out,buf.getvalue())
        if truth or ix%10==0:
            print(mode,ix,r.tic,len(x),round(time.perf_counter()-t0,2),
                  [round(float(x[x.sign==s].score.max()),3)for s in [1,-1]],note.get('check',{}).get('rank','-'),flush=True)
def collect(mode):
    rows=[];audit=[]
    sig=signature()
    for f in sorted((W/('fine_'+mode)).glob('*.npz')):
        note,x=unpack(f)
        tic=note['binding']['tic']
        assert note['binding']==dict(**sig,peaks=H(W/mode/f.name),tic=tic)
        x['tic']=tic;x['rank']=x.groupby('sign').cumcount()+1
        rows.append(x)
        if 'check' in note:
            a=note['coarse']
            audit.append(dict(tic=tic,input_sign=a['sign'],radius=a['rad'],events=a['visits'],period=a['period'],
                              coarse_rank=a['rank'],**note['check']))
    return pd.concat(rows,ignore_index=True),pd.DataFrame(audit)
if __name__=='__main__':
    if not __debug__: raise RuntimeError
    run(sys.argv[1],*map(int,sys.argv[2:]))

