"""Measure period and epoch recovery on designated positives and symmetric injections.

These are sensitivity diagnostics, with an explicit window function cut. They are
not estimates of occurrence, completeness in the whole sample, or false positives.
"""
from whiten import *
RPT=Path(__file__).resolve().parents[1]/'reports'/'discovery'
ACTUAL={
 52005579:('Gliese 12 b',12.7614706,2458.900535,1.04978),
 44898913:('LP 890-9 c',8.457463,2520.70598,.9593),
 150428135:('TOI-700 d',37.423457,3763.01612,3.3029),
 271971130:('TOI-715 b',19.2879579,1327.552087,2.1841643),
 420112589:('TOI-1452 b',11.0619037,1691.53976,1.682165),
 235678745:('TOI-2095 c',28.1722501,1704.29023,3.39834),
 198485881:('TOI-2257 b',35.1896444,2606.202888,3.3254029)}
def epochs(data,p,t0,d):
    a=[]
    for m,t,*_ in data:
        if not len(t):continue
        j0=int(np.ceil((t.min()-t0)/p));j1=int(np.floor((t.max()-t0)/p))
        for j in range(j0,j1+1):
            tc=t0+j*p
            if np.sum(np.abs(t-tc)<.45*d)>.48*d*180:a.append((tc,int(m['SECTOR'])))
    return a
def evaluate(df,p,t0,d,sgn,times):
    out=dict(nobs=len(times),nsec=len(set(j[1] for j in times)),full=False,rank=0,top_period=np.nan,
        peak_z=np.nan,phase_match=np.nan,period_ratio=np.nan,matched_z=np.nan,same_centers=0,closest_ratio=np.nan,opposite_z=np.nan)
    if not len(df) or len(times)<2:return out
    anti=df[df.sign==-sgn]
    if len(anti):out['opposite_z']=float(anti.nlargest(1,'score').z.iloc[0])
    x=df[df.sign==sgn].sort_values('score',ascending=False)
    if not len(x):return out
    tc=np.array([a[0]for a in times])
    for i,k in enumerate(x.itertuples(),1):
        err=np.abs(delta(tc,k.P,k.T))/d
        f=np.mean(err<.45)
        if i==1:
            out.update(top_period=k.P,peak_z=k.z,phase_match=f,period_ratio=k.P/p)
        if f>out['same_centers']:
            out.update(same_centers=f,closest_ratio=k.P/p)
        if (abs(k.P/p-1)<.001 and f>=.8):
            out.update(full=True,rank=i,matched_z=k.z)
            break
    return out
def run(r,data,params,method,mask,synthetic):
    p,t0,d,amp=params
    inj=(p,t0,d,amp)if synthetic else None
    if method=='white':res=scan_white(r,data,mask=mask,inject=inj,nsmax=42)
    else:res=search(r,grid(data,mask=mask,inject=inj),nmax=7,nsmax=44)
    a=evaluate(res,p,t0,d,1 if amp>0 else -1,epochs(data,p,t0,d))
    return dict(tic=r.tic,method=method,masked=len(mask),period=p,t0=t0,duration_h=d*24,
        injected_ppm=amp if synthetic else 0.,**a)
def synthetic_set(limit):
    stars0=stars().iloc[:745]
    stars0=stars0[(stars0.group!='control')&(~stars0.auto)&stars0.n.between(3,7)]
    stars0=stars0.sample(frac=1,random_state=740321)
    i=0
    for r in stars0.itertuples():
        data=list(unpack(r.tic));rng=np.random.default_rng(int(r.tic))
        for rep in range(40):
            p=np.exp(rng.uniform(np.log(r.prv*1.01),np.log(min(r.pem,r.prg*1.8))))
            t0=1400+p*rng.random()
            d=r.td/24*(p/r.prg)**(1/3)*np.sqrt(1-rng.uniform(0,.8)**2)
            times=epochs(data,p,t0,d)
            if len(times)>=3 and len(set(v for u,v in times))>=2:break
        else:continue
        radius=(.9,1.15,1.4,1.6)[i%4]
        amp=1.e6*(radius/(109.076*r.rad))**2
        yield r,data,(p,t0,d,amp),radius
        i+=1
        if i>=limit:break
def main(which,limit=24):
    RPT.mkdir(exist_ok=True,parents=True)
    df=stars();kernel()
    out=[]
    if which=='controls':
        for tic,(name,p,e,dh) in ACTUAL.items():
            r=next(df[df.tic==tic].itertuples())
            data=list(unpack(r.tic))
            for method in ['box','white']:
                z=run(r,data,(p,e,dh/24,1.),method,CONTROL_MASK.get(tic,[]),False)
                out.append(dict(name=name,**z))
                print(name,method,round(z['period_ratio'],5),z['rank'],round(z['peak_z'],2),flush=True)
        pd.DataFrame(out).to_csv(RPT/'positive_controls.csv',index=False)
    elif which=='inject':
        for r,data,(p,e,d,amp),radius in synthetic_set(limit):
            for method in ['box','white']:
                for sign in [1,-1]:
                    z=run(r,data,(p,e,d,sign*amp),method,[],True)
                    out.append(dict(radius=radius,**z))
            print(r.tic,len(out),radius,round(p,2),[j['rank'] for j in out[-4:]],flush=True)
        x=pd.DataFrame(out)
        print(x.groupby(['method','radius',x.injected_ppm>0]).full.agg(['size','sum']))
        x.to_csv(RPT/'injection_trials.csv',index=False)
    else:raise ValueError(which)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 24)
