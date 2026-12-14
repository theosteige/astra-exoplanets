"""Discovery stress test. Detect a strong opposite-sign flare in the baseline
of an apparent event. Double-sided test and whole-event removal are diagnostics.
"""
from diagnose import *
def assess(raw,a):
    p,ep,d,ing,sgn=[a[k]for k in ['period','epoch','dur','ing','sign']]
    by={k[0]:k for k in raw};ev=np.asarray(a['events']);report=[];suspicious=[]
    for i,(sec,cycle,tc,n,sig,xo,bo)in enumerate(ev):
        q=by[int(sec)];t,y,dt,s=q[1:]
        x=(t-tc)*24./d;ix=(abs(x)<=3.45);y=y[ix]*sgn;x=x[ix]
        windows=packed([q]);best=None;support=[]
        for w in (.38,.64,1.,1.5):
            times=tc+np.r_[np.linspace(-3.38,-.56,19),np.linspace(.56,3.38,19)]*d/24.
            z=phases(windows,times,118.,w*d,.14,-sgn)
            scores=z[:,0]/np.sqrt(np.maximum(1.e-20,z[:,1]));j=int(np.argmax(scores))
            cand=dict(tc=times[j],dt_d=(times[j]-tc)*24./d,other_z=scores[j],width_d=w)
            if not best or cand['other_z']>best['other_z']:best=cand
        off=abs(x)>=.75
        if off.sum()>=4 and (~off).sum():
            base=np.median(y[off]);noise=max(s,mad(y[off]))
            oppmin=(base-y[off].min())/noise
            xx=x.copy();mid=abs(x)<.5
            z_med=(y[mid].mean()-base)*sqrt(mid.sum())/noise if mid.sum()else 0.
            xmed=np.median(y[off]);hi=xmed+2.6*noise;lo=xmed-2.6*noise
            u=sgn*q[2].copy();u[ix]=np.where(off,np.clip(y,lo,hi),y)
            arr=(int(sec),t,u,dt,s)
            z=phases(packed([arr]),np.array([tc]),118.,d,ing,1)[0]
            clip=z[0]/sqrt(z[1])if z[1]>0 else 0.
            best.update(oppmin=oppmin,z_med=z_med,z_clip=clip)
        bad=best['other_z']>=5.5 and best['other_z']>1.17*abs(xo/sqrt(bo))
        if bad:suspicious.append(i)
        best.update(sec=int(sec),cycle=int(cycle),original=tc,original_z=xo/sqrt(bo),veto=bool(bad))
        report.append(best)
    remain=ev[~np.isin(np.arange(len(ev)),suspicious)]
    info=total(remain)
    return dict(period=p,sign=sgn,nflag=len(suspicious),original=a['adjusted'],reduced=info['z']/a['scale'],drop=info['drop']/a['scale'],n=info['n'],events=report)
def run(names):
    w=jobs();out=Path('excursions');out.mkdir(exist_ok=True)
    for name in names:
        idx,j=map(int,name.split('.'))
        g=list(w)[idx-1]
        a=saved(g,'checks')['tests'][j]
        r,m,cs=load(g,w);res=assess(data_for(cs),a)
        print('STRESS',name,res['nflag'],round(res['original'],2),round(res['reduced'],2),round(res['drop'],2),res['n'],flush=True)
        if res['nflag']:
            for entry in res['events']:
                if entry['veto']:print({k:round(v,4) for k,v in entry.items()},flush=True)
        dump(res,out/f'{g}_{j}.json.gz')
if __name__=='__main__':run(sys.argv[1:])
