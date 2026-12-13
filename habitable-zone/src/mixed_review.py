"""Separate instrument and extraction checks for recurring mixed-cadence signals.

All visits come from the unlocked discovery set, including when testing QLP
against SAP or one duration against another. This step is for triage only.
"""
import mixed_search as ms
from mixed_search import np,pd,gzip,io,hashlib,json,Path,sys,DT,mad,save,OUT,hf
from profile_events import measure
from review import rate
from harmonics import periodogram
import time
def shape(x,e,r=.14):
    """Exposure average of a trapezoid with unit depth, duration and area 1-r."""
    def prim(a):
        u=np.clip(abs(a),0.,.5)
        return np.sign(a)*(u-np.maximum(0.,u-(.5-r))**2/(2*r))
    return np.clip((prim(x+e*.5)-prim(x-e*.5))/e,0.,1.)
def spec(data):
    out=[]
    for m,t,p,s,e in data:
        if len(t)<30:continue
        f=np.asarray(p,dtype='d');g=np.asarray(s,dtype='d')
        step=np.median(e);dc=(np.diff(t)<1.65*step/86400)
        white=[max(12.,mad(np.diff(q)[dc])*.7071/np.median(q)*1.e6)for q in [f,g]]
        crowd=m.get('CROWDSAP')or 1.
        crowd=float(np.clip(crowd,.25,1.))if np.isfinite(crowd)else 1.
        out.append((m,t,f,g,np.asarray(e,dtype='d'),step,white,crowd))
    return out
def events(pieces,period,base,d,second=True,quad=True,anti=False):
    records=[]
    for m,t,p,s,e,step,white,crowd in pieces:
        lo=int(np.ceil((t[0]-base-d*.58)/period));hi=int(np.floor((t[-1]-base+d*.58)/period))
        for j in range(lo,hi+1):
            tc=base+j*period
            sl=slice(*np.searchsorted(t,[tc-d*3.05,tc+d*3.05]))
            x=(t[sl]-tc)/d;exp=e[sl]/86400/d
            if len(x)<9:continue
            g=shape(x,exp)
            tr=g>.15
            o=(abs(x)>.68)&(g<.015)
            left=(x<0)&o;right=(x>0)&o
            if min(left.sum(),right.sum())<3 or (g@exp)<.39:continue
            w=e[sl]/step
            X=np.column_stack([np.ones_like(x),x,-g,x*x])
            for k in range(2 if second else 1):
                z=(p,s)[k][sl]
                if np.median(z)<=0.:continue
                z=(z/np.median(z)-1.)*1.e6
                y=z.copy()
                lim=max(10.,white[k]*.82)
                for degree in ([1,2]if k==0 and quad else [1]):
                    q=X[:,:degree+2]
                    W=w.copy()
                    if degree==2:
                        W[abs(x)>2.27]=0
                        if min(W[left].sum(),W[right].sum())<2.8:continue
                    om=W.copy()
                    for step_i in range(3):
                        A=(q.T*om)@q
                        try:cov=np.linalg.inv(A)
                        except np.linalg.LinAlgError:break
                        if cov[2,2]<=0 or cov[2,2]>20.:break
                        beta=cov@(q.T@(y*om));res=y-q@beta
                        use=o&(om>0)
                        if use.sum()<5:break
                        white_local=max(lim,mad(np.diff(res))/np.sqrt(2.))
                        sig=max(white_local,mad(res[use]))
                        om=np.where(o,W*np.clip(1.-(res/sig/5.2)**2,0.,1.)**2,W)
                    else:
                        erb=white_local*np.sqrt(cov[2,2])
                        # Assess excess scatter on half-duration intervals.
                        index=np.floor((x+3.1)/.52).astype('i')
                        b=np.bincount(index[use],weights=om[use])
                        valid=b>max(.8,.18*d*86400/step)
                        if valid.sum()>=5:
                            means=np.bincount(index[use],weights=(om*res)[use])[valid]/b[valid]
                            red=np.sqrt(max(0.,mad(means)**2-white_local**2/np.median(b[valid])))
                        else:red=np.sqrt(max(0.,sig**2-white_local**2))
                        scale=crowd if k else 1.
                        err=max(.1,np.hypot(erb,.82*red))/scale
                        dep=beta[2]/scale
                        if not np.isfinite(dep+err):continue
                        records.append(dict(sec=int(m['SECTOR']),cycle=j,tc=tc,series='q'if degree==2 else ('p','s')[k],source=m.get('kind','2min'),dep=dep,err=err,z=dep/err,white=white_local,red=red,peak=np.max(abs(res[o]))/white_local,rawz=dep*scale/erb,med=-np.median((res-beta[2]*g)[tr])/scale,cov=min(1.,g@exp/.86),wrms=np.sqrt(np.mean(res[tr]**2))/white_local,n=int(tr.sum())))
    return records
def rivals(parts,p,b,d,sign):
    h=min(int(p/(d*3.2)),320)
    if h<2:return {}
    q=np.arange(2,h+1);P=p/q;num=np.zeros(len(q));den=num.copy();cnt=num.copy();amps=[]
    for u,rot in parts:
        if u is None:continue
        periods,a,sd=rot
        idx=(periods<p*.67)&(a>sd*.22)
        if sum(idx):amps.extend(zip(p/periods[idx],a[idx]/sd))
        A=ms.one_filter(u,max(5,round(d/DT)))
        if A is None:continue
        t=A[:,0]
        lo=np.ceil((t[0]-b)/P).astype(int);hi=np.floor((t[-1]-b)/P).astype(int)
        n=np.maximum(hi-lo+1,0)
        ids=np.repeat(np.arange(len(q)),n)
        j=np.arange(len(ids))+(lo-n.cumsum()+n)[ids]
        mask=(j%q[ids])!=0;ids=ids[mask];j=j[mask]
        t2=b+j*P[ids];idx=np.clip(np.searchsorted(t,t2-.5*DT),0,len(t)-1)
        k=abs(t[idx]-t2)<DT*.55
        ids=ids[k];idx=idx[k]
        z=np.clip(A[idx,1]*sign,-6.,6.);w=A[idx,2]
        num+=np.bincount(ids,weights=z*w,minlength=len(q))
        den+=np.bincount(ids,weights=w*w,minlength=len(q))
        cnt+=np.bincount(ids,minlength=len(q))
    Z=np.divide(num,np.sqrt(den),out=np.zeros_like(num),where=(den>0)&(cnt>=2))
    j=np.argmax(Z)
    a=np.array(amps).reshape((-1,2))
    sel=a[np.abs(a[:,0]-np.rint(a[:,0]))<np.clip(a[:,0]*.0015,.012,.08)]
    return dict(extra_z=Z[j],extra_p=P[j],div=int(q[j]),additional=int(cnt[j]),extra_depth=num[j]/den[j]if den[j]>0 else 0.,rot_n=len(sel),amp=max(sel[:,1],default=0.))
def gather(meta):
    lines=[]
    for p in sorted(ms.BOTH.glob('*.csv.gz')):
        data=gzip.decompress(p.read_bytes()).splitlines()
        if len(data)>1:lines.extend(data if not lines else data[1:])
    if not lines:return pd.DataFrame()
    x=pd.read_csv(io.BytesIO(b'\n'.join(lines)))
    s=meta.rename(columns={'sectors':'visits','score':'priority0'})
    x=x.merge(s['tic group rad mass tmag ts ruwe prv pem ntce visits reserve ffi_train ffi_test ntest'.split()],on='tic')
    y=x.groupby(['tic','kind','sign'],as_index=False).score.max().rename(columns={'score':'opp'})
    y['sign']*=-1
    x=x.merge(y,how='left',on=['tic','kind','sign']).fillna({'opp':5.7})
    x['strength']=x.score-.36*(x.opp.clip(5.7,14.)-5.7)-.8*np.maximum(np.sqrt(x.chi)-1.25,0)-.44*(x.n2<3)-.38*(x.minz<-2.)
    return x.sort_values('strength',ascending=False)
def keep(x):
    return x[(x['rank']<=5)&(x.sectors>=2)&(x.nvisit>=2)&x.rp.between(.27,3.)&x.P.between(x.prv*.80,x.pem*1.23)&x.dr.between(.365,1.34)&(((x.kind=='multi')&((x.strength>5.8)|((x.strength>5.32)&(x['rank']==1)&(x.n2>=3))))|((x.kind=='two')&(x.strength>6.23)))]
def assess(stars,pool,maxn=None):
    folder=OUT/'mixed_events';folder.mkdir(exist_ok=True)
    idx={r.tic:r for r in stars[stars.tic.isin(pool.tic)].itertuples(index=False)}
    rows=[];new=0;start=time.monotonic()
    for tic,x in pool.groupby('tic',sort=False):
        info=idx[tic];data=None;parts=None
        for r in x.itertuples(index=False):
            key=f'{tic}_{r.sign}_{r.P:.10f}_{r.T:.8f}_{r.D:.8f}_{r.sources[:9]}'
            fn=folder/(key+'.json')
            if fn.is_file():out=json.loads(fn.read_bytes())
            else:
                if maxn and new>=maxn:continue
                if data is None:
                    data=ms.records(info);pieces=spec(data)
                    assert r.sources==hashlib.sha256('\n'.join(m['sha256']for m,*_ in data).encode()).hexdigest()
                ev=events(pieces,r.P,r.T,r.D*1.12)
                out={k+'_'+key:v for k in ('p','s','q')for key,v in measure(ev,k,r.sign).items()}
                if min(out.get('p_z',0),out.get('s_z',0))>3.65:
                    if parts is None:
                        parts=[(ms.prepare(*a,info.td/24),periodogram(a[1],a[2]))for a in data if len(a[1])>150]
                    out.update(rivals(parts,r.P,r.T,r.D,r.sign))
                save(fn,json.dumps(out).encode());new+=1
            if out:rows.append({**r._asdict(),**out})
            if new and new%100==0:print('processed',new,round(time.monotonic()-start,1),flush=True)
    d=pd.DataFrame(rows)
    if len(d):
        for key in ['extra_z','amp','rot_n','q_z','s_z','p_rms','p_z','p_chi','p_n','p_peak','p_drop','p_worst']:
            if key not in d:d[key]=0.
        d=rate(d)
    return d
def run(maxn=None):
    stars,_=hf.check_inputs()
    x=gather(stars)
    if not len(x):return
    pool=keep(x)
    print('stars',x.tic.nunique(),'rows',len(x),'selected',len(pool),'targets',pool.tic.nunique(),flush=True)
    d=assess(stars,pool,maxn)
    if not len(d):return
    d.to_csv(OUT/'mixed_ranking.csv',index=False)
    for sg in [1,-1]:
        w=d[(d.sign==sg)&~d.harmonic&(d.p_n>=2)&(d.s_z>=3.)&(d.p_rms<2.5)]
        print('sign',sg,'n',len(w),'rated>7',sum(w.rating>=7.))
        col='tic P rp flux dr z opp p_n p_z q_z s_z p_drop p_worst p_chi p_rms extra_z rating'.split()
        print(w.drop_duplicates('tic')[col].head(12 if sg>0 else 4).round(3).to_string(index=False))
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else None)
