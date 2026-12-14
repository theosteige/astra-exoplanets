"""Explore sign symmetry, half periods, cadence leverage and rotation in retained clocks."""
from fold_aperture import *
from astropy.timeseries import LombScargle
import warnings


def robust(X,y,fitmask):
    keep=fitmask.copy()
    for _ in range(4):
        rhs=X[keep].T@y[keep]
        beta=solve(X[keep].T@X[keep]+np.eye(X.shape[1])*2.e-5,rhs,assume_a='pos')
        resid=y-X@beta
        keep=fitmask&(abs(resid)<4.5*max(mad(resid[keep]),10.))
    return resid


def remove(t,y,exclude):
    # Exercise two modulation models. The selected and half-period windows
    # are never used to determine a rotation frequency or to fit harmonics.
    mat=spline_knots(t,t.min(),t.max(),max(3,int(np.ptp(t)/5.0)))
    mat2=spline_knots(t,t.min(),t.max(),max(3,int(np.ptp(t)/1.5)))
    first=robust(mat,y,exclude)
    floor=4.5*max(10.,mad(first[exclude]))
    ls=LombScargle(t[exclude],np.clip(first[exclude],-floor,floor))
    freq,power=ls.autopower(minimum_frequency=1./12,maximum_frequency=5.,samples_per_peak=18,method='fast')
    i=int(np.argmax(power));p=1./freq[i]
    a=2.*np.pi*t/p
    n=min(6,max(1,int(p/.165)))
    B=np.column_stack([fun(k*a)for k in range(1,n+1)for fun in (np.sin,np.cos)])
    X=np.column_stack([mat,B])
    X2=np.column_stack([mat2,B,B*((t-t.mean())/t.std())[:,None]])
    short=robust(X,y,exclude)
    drift=robust(X2,y,exclude)
    return short,drift,dict(short_period=p,power=power[i],harmonics=n,
                            broad=mad(first[exclude]),after=mad(short[exclude]),after_drift=mad(drift[exclude]))


def cell(y,sig,t,tc,d,sg):
    return fit(t,y,sig,tc,d,sg,1,3.25)


def leverage(t,y,sig,v,tc):
    core=np.flatnonzero(abs(t-tc)<.62*v['d']+.5*CAD)
    values=[]
    for i in core:
        good=np.arange(len(t))!=i
        z=cell(y[good],sig,t[good],tc,v['d'],v['sign'])
        if z:values.append((z['z'],z))
    if values:return min(values,key=lambda x:x[0])[1]


def run():
    specs,inv=verify()
    reference=pd.read_csv(OUT/'screen.csv')
    stars=reference[reference.priority|reference.epic.isin(EXISTING)]
    known=pd.read_csv(ROOT/'known_models.csv')
    summary=[];allrows=[];rotations=[]
    for e,sub in specs.reset_index().groupby('epic'):
        if e not in set(stars.epic):continue
        V=sub.to_dict('records')
        chosen=[v for v in V if v['index']in set(stars['index'])]
        for c in (5,18):
            t,f,loc,keep,white=read(e,c,inv[e,c],known)
            guard=protected(t,V)
            for label in ('FCOR','SFF','PDC'):
                k=keep&np.isfinite(f[label]);u=t[k];y=f[label][k]
                if len(y)<220:continue
                model,drift,meta=remove(u,y,guard[k])
                rotations.append(dict(epic=e,campaign=c,source=label,**meta))
                sig=scale(u,y)
                for v in chosen:
                    key=dict(epic=e,index=v['index'],sign=v['sign'],p=v['p'],source=label,campaign=c)
                    for variant,delta,values in [('line',0,y),('rot',0,model),('drift',0,drift),
                                                 ('omit',0,drift),('opposite',.5,drift),
                                                 ('third_a',1./3,drift),('third_b',2./3,drift)]:
                        e0=v['first']+delta*v['p']
                        for j in epochs(u,e0,v['p']):
                            tc=e0+j*v['p']
                            if variant=='omit':z=leverage(u,values,sig,v,tc)
                            else:z=cell(values,sig,u,tc,v['d'],v['sign'])
                            if z:allrows.append(dict(**key,variant=variant,cycle=j,**z))
    table=pd.DataFrame(allrows)
    for keys,q in table.groupby(['index','epic','sign','p','source','variant']):
        row=aggregate(q.to_dict('records'))
        present=set(q.campaign)
        row.update(c5=5 in present,c18=18 in present)
        summary.append(dict(zip(('index','epic','sign','p','source','variant'),keys),**row))
    emit('rotation',rotations)
    emit('rotation_events',allrows,True)
    emit('rotation_tests',summary)
    stats=pd.DataFrame(summary)
    sel=stats[(stats.sign==1)&(stats.source=='FCOR')]
    print(sel.pivot(index='epic',columns='variant',values='z').round(2).to_string())
    d=stats[stats.variant=='drift'].pivot(index='epic',columns='source',values='z')
    print(d.round(2).to_string())


if __name__=='__main__':run()
